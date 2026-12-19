//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_ja_sweep.cpp
//! \brief rad_vet/ray_jiang (read only when named, false): pass A of a shell, and the
//! tables of both passes.
//!
//! The directions are ray_local's 126, held at their local (mu, psi) index (frame e_r,
//! e_theta, e_phi).  A reader's path is the fixed-local characteristic, the rhumb line:
//! r' = mu, the angular rate sin(zeta)/r at the constant heading psi, so
//!   lambda = (sin zeta/|mu|) |ln(r/r_u)|,  theta_u = theta - cos(psi) lambda,
//!   phi - phi_u = tan(psi) ln(tan(theta/2)/tan(theta_u/2)),  ds = |r - r_u|/|mu|,
//! every foot on the upwind shell (no turned rays), phi-free.  The foot's light is the
//! bilinear read of the same index d.  The curvature is the cell's angular flux (Jiang
//! 2021, first-order upwind, advective form): loss per length A_d = a_mu + a_psi, gain
//! Q_d = a_mu Ibar_up + a_psi I_psiup from the cell's other directions.  With
//! c = chi + A, tau = c ds, e = exp(-tau), g = (1 - e)/tau the segment is
//!   I = I_f e + [chi S/c part, today's split segment] + Q_f (g - e)/c + Q (1 - g)/c
//! (ray_jiang_lin, Q linear along the path from Q_f, the same neighbours read at the
//! foot; false: Q held, R = (1 - e)/c, no Q_f).  Pass A (here, per cell x direction)
//! leaves P (all but the Q term) in vgd_i and R, the step's factor, S in vgd_ja_x; pass
//! B (sc_jang.cpp, per cell, directions in increasing mu) adds R Q and takes the step.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"

namespace radvet {

namespace {
constexpr int kJaCnt[8] = {1, 4, 6, 8, 10, 10, 12, 12};   // (ray_local's ring counts)

// the rhumb foot of local direction (mu, mt, mp) at band row j of block m, radius r, to
// radius ru: the foot's offsets from the reader (dj, dk), fractions, theta there
struct ScJaFoot {
  int dj, dk;
  Real uj, uk, thu;
};

// the band read of a value outside the block's interior: out of line (a rare path; its
// inlined copies made the shell kernels instruction-fetch bound)
__attribute__((noinline)) KOKKOS_FUNCTION
Real ScJaBand(const ScOvRd &rd, const int m, const int d, const int kk, const int jj,
              const int s) {
  return rd(m, d, kk, jj, s);
}

struct ScJaSolve {
  bool inw, emi, tbh, dop, lin, lev;
  int lcb, n1, is, ie, wb, nx2, nx3, c2, c3, n, d0, spe, bko, bjo, mo0;
  Real iemit, itop;
  Kokkos::Array<int, 17> off;
  decltype(RadiationVet::vgd_dir) dir;
  decltype(RadiationVet::vgd_trig) tg;
  decltype(MeshBlock::mb_size) sz;
  ScLG lg;
  DvceArray2D<Real> x1v, x1f;
  DvceArray5D<Real> cs;
  decltype(RadiationVet::vray_bf) bv;
  decltype(RadiationVet::vray_cnt) cnt;
  decltype(RadiationVet::vgd_x1f) xf;
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK tdk;
  ScOvRd rd;
  DvceArray1D<int> mo, lcv;
  DvceArray1D<Real> amu;
  DvceArray2D<Real> gg, ow, X;
  DvceArray2D<int> up, oi;

  KOKKOS_INLINE_FUNCTION
  int Lc(const int m) const {return lev ? lcv(m) : lcb;}

  // the loss per length of direction d (ring rr) at radius r, cot theta ct
  KOKKOS_INLINE_FUNCTION
  Real Loss(const int d, const int rr, const Real r, const Real cot) const {
    return (amu(rr) + gg((cot > 0.0) ? 0 : 1, d)*fabs(cot))/r;
  }

  KOKKOS_INLINE_FUNCTION
  void Foot(const int m, const int j, const Real mu, const Real mt, const Real mp,
            const Real r, const Real ru, ScJaFoot &o) const {
    const Real th = lg.Th(sz, m, j, wb);
    const Real sz2 = mt*mt + mp*mp;
    Real dth = 0.0, dph = 0.0;
    if (sz2 > 0.0) {
      const Real sn = sqrt(sz2), cps = mt/sn, sps = mp/sn;
      const Real lam = sn/fabs(mu)*fabs(log(r/ru));
      dth = cps*lam;
      const Real thu = th - dth;
      if (fabs(dth) > 1.0e-8) {
        dph = sps/cps*log(tan(0.5*th)/tan(0.5*thu));
      } else {
        dph = sps*lam/sin(th);
      }
    }
    o.thu = th - dth;
    const int sj = lg.Sj(m, wb);
    const Real fj = (j + sj) + (o.thu - th)/lg.Dx2(sz, m);
    const Real fk = -dph/lg.Dx3(sz, m);
    o.dj = static_cast<int>(floor(fj)) - sj - j;
    o.dk = static_cast<int>(floor(fk));
    o.uj = fj - floor(fj);
    o.uk = fk - floor(fk);
  }

  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {
    const int dd = c % 63;
    int t = c/63;
    const int j = wb + t % nx2;
    t /= nx2;
    const int k = wb + t % nx3;
    int m = t/nx3;
    if (lev) {m = mo(mo0 + m);}
    Body(d0 + dd, j, k, m, si, sl, c);
  }
  int si = 0, sl = 0;

  KOKKOS_INLINE_FUNCTION
  void Body(const int d, const int j, const int k, const int m, const int i, const int l,
            const int c) const {
    const Real mu = dir(d,0), mt = dir(d,1), mp = dir(d,2);
    const Real st = tg(m,k-wb,j-wb,0), ct = tg(m,k-wb,j-wb,1);
    const Real sp = tg(m,k-wb,j-wb,2), cp = tg(m,k-wb,j-wb,3);
    Real nx, ny, nz;
    ScLocCart(mu, mt, mp, st, ct, sp, cp, nx, ny, nz);
    int rr = 0;
    while (rr < 15 && off[rr + 1] <= d) {++rr;}
    const Real r = x1v(m,i);
    const Real gc = ScGam(bv, dop, m, k + bko, j + bjo, i, nx, ny, nz);
    const Real gs = 1.0/SQR(SQR(gc));
    const Real ch0 = exp(cs(m,0,k,j,i))*gc, s0 = exp(cs(m,1,k,j,i))*gs;
    const Real A = Loss(d, rr, r, ct/st);
    const Real ce = ch0 + A, se = s0*(ch0/ce);
    const Real amu_ = fabs(mu);
    Real iv, ds, tau, qf = 0.0;
    int typ = 1;
    const int lc = Lc(m);
    // (the neighbours' boundary light: the gain's value at the foot, Qf = A_f I_b)
    if (inw && l == n1 - 1 && (xf(m) & 2)) {
      // top face: extrapolated S (vacuum) or the bath, attenuated
      const Real rtop = x1f(m,ie+1);
      ds = (rtop - r)/amu_;
      const Real sbl = exp(ScLab(cs, dop, 1, m, k, j, i-1, nx, ny, nz));
      iv = ScTopInflow(ce, ds, se, sbl*(ch0/ce), tbh, itop);
      tau = ce*ds;
      typ = 0;
      if (lin && tbh) {
        ScJaFoot f;
        Foot(m, j, mu, mt, mp, r, rtop, f);
        qf = Loss(d, rr, rtop, cos(f.thu)/sin(f.thu))*itop;
      }
    } else {
      typ = (!inw && l == lc) ? 2 : 1;
      const int iu = inw ? (i + 1) : ((typ == 2) ? i : (i - 1));
      const Real ru = (typ == 2) ? x1f(m,i) : x1v(m,iu);
      ds = fabs(r - ru)/amu_;
      const Real rf = inw ? x1f(m,i+1) : x1f(m,i);
      const Real dso = (typ == 2) ? ds : fmin(fabs(r - rf)/amu_, ds);
      ScJaFoot f;
      Foot(m, j, mu, mt, mp, r, ru, f);
      int j0 = j + f.dj, k0 = k + f.dk;
      Real uj = f.uj, uk = f.uk;
      bool clp = false;   // (ScJaTables stops on a foot beyond the band: none here)
      if (j0 < 0) {j0 = 0; uj = 0.0; clp = true;}
      if (j0 > c2 - 2) {j0 = c2 - 2; uj = 1.0; clp = true;}
      if (k0 < 0) {k0 = 0; uk = 0.0; clp = true;}
      if (k0 > c3 - 2) {k0 = c3 - 2; uk = 1.0; clp = true;}
      if (clp) {Kokkos::atomic_add(&cnt(0), 1.0);}
      const ScSt4 st4{k0, k0 + 1, j0, j0 + 1, uj, uk};
      ScLabMemo lab;
      auto fC = [&](const int v, const int kk, const int jj, const int ii) -> Real {
        return lab(cs, dop, v, m, kk, jj, ii, nx, ny, nz);
      };
      // (every cell with the reader's angular loss: ln(chi + A), ln(S chi/(chi + A)))
      auto fCe = [&](const int v, const int kk, const int jj, const int ii) -> Real {
        const Real lc0 = fC(0, kk, jj, ii);
        const Real a = log1p(A*exp(-lc0));
        return (v == 0) ? (lc0 + a) : (fC(1, kk, jj, ii) - a);
      };
      const Real p2 = r*r*(1.0 - mu*mu), zr = r*amu_;
      if (typ == 2) {
        // the inner face: emission, or the diffusion intensity for the face's mu (the
        // rhumb line keeps mu)
        Real ifc = 0.0;
        iv = ScInnerFace(st4, fC, i, emi, iemit, x1f(m,i), x1v(m,i), x1v(m,i+1), p2, ce,
                         ds, se, amu_, 0.0, &ifc, emi ? nullptr : &cnt(3));
        tau = ce*ds;
        if (lin) {
          // the psi neighbour: the same ring's face light; the mu neighbour: its ring's
          // (0 for mu <= 0)
          const Real cot = cos(f.thu)/sin(f.thu), rfi = x1f(m,i);
          const int sf = (cot > 0.0) ? 0 : 1;
          const Real apsi = gg(sf, d)*fabs(cot)/rfi;
          Real im = 0.0;
          const int q0 = oi(d,0);
          if (q0 >= 0 && dir(q0,0) > 0.0) {
            Real iq = 0.0;
            ScInnerFace(st4, fC, i, emi, iemit, x1f(m,i), x1v(m,i), x1v(m,i+1), p2, ce,
                        ds, se, dir(q0,0), 0.0, &iq, nullptr);
            im = iq;
          }
          qf = amu(rr)/rfi*im + ((up(sf,d) >= 0) ? apsi*ifc : 0.0);
        }
      } else {
        int c3s;
        const int64_t b = vi.Base(m, iu, c3s);
        auto fIq = [&](const int q, const int kk, const int jj) -> Real {
          const bool act = (kk >= wb && kk < wb + nx3 && jj >= wb && jj < wb + nx2);
          return act ? vi.d(b + q + static_cast<int64_t>(n)*(kk + static_cast<int64_t>(c3s)*jj))
                     : ScJaBand(rd, m, q, kk, jj, iu);
        };
        auto fI4 = [&](const int kk, const int jj) -> Real {return fIq(d, kk, jj);};
        const Real ivu = st4.Interp(fI4);
        auto line = [&](const int v) {
          return exp(st4.Interp([&](const int kk, const int jj) {
            return fCe(v, kk, jj, iu);
          }));
        };
        const Real chu = line(0), su = line(1);
        const bool ok[4] = {true, true, true, true};
        const int iu2 = 2*iu - i;
        const int iuu = (iu2 >= is && iu2 <= ie) ? iu2 : iu;
        const int id2 = 2*i - iu;
        const int idd = (id2 >= is && id2 <= ie) ? id2 : i;
        const Real dv = (spe == 4) ?
                        ScOwnD0(cs, x1f, xf(m), 1, m, k, j, i, id2, is, ie, s0) : 0.0;
        iv = ScSegFinish(st4, fI4, fI4, fCe, ok, iu, k, j, i, ivu, ivu, chu, su, ce, se,
                         ds, dso, true, spe, 1, l, lc, p2, x1f(m,i), zr, 3, iuu, idd,
                         nullptr, 0, dv);
        tau = chu*(ds - dso) + ce*dso;
        if (lin) {
          const Real cot = cos(f.thu)/sin(f.thu);
          const int sf = (cot > 0.0) ? 0 : 1;
          Real im = 0.0;
          for (int e = 0; e < 4; ++e) {
            const int q = oi(d,e);
            if (q < 0) {break;}
            im += ow(d,e)*st4.Interp([&](const int kk, const int jj) {
              return fIq(q, kk, jj);
            });
          }
          const int qp = up(sf, d);
          const Real ip = (qp >= 0) ? st4.Interp([&](const int kk, const int jj) {
            return fIq(qp, kk, jj);
          }) : 0.0;
          qf = (amu(rr)*im + gg(sf, d)*fabs(cot)*ip)/ru;
        }
      }
    }
    // the Q terms' weights over the path (c = tau/ds)
    const Real ex = exp(-tau);
    const bool big = (tau > 1.0e-6);
    const Real gq = big ? (1.0 - ex)/tau : 0.0;
    Real R;
    if (lin) {   // (1 - g)/c and (g - e)/c, small tau by their series
      R = ds*(big ? (1.0 - gq)/tau : (0.5 - tau/6.0));
      iv += qf*ds*(big ? (gq - ex)/tau : (0.5 - tau/3.0));
    } else {     // (1 - e)/c
      R = ds*(big ? gq : (1.0 - 0.5*tau));
    }
    const Real dst = (typ == 2) ? 0.0 : ds;
    vi(m,d,k,j,i) = iv;
    X(0,c) = R;
    X(1,c) = tdk.Tl(ce, dst);
    X(2,c) = s0;
  }
};
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScJaTables
//! \brief ray_jiang's angular tables (once), and that every foot lies in the band

void RadiationVet::ScJaTables() {
  if (vgd_ja_amu.extent_int(0) == 16) {return;}
  const int n = vgd_n;
  if (n != 126) {ScFatal("ray_jiang: the set is not ray_local's 126 directions");}
  const std::vector<double> &B = vgd_base;
  int off[17], nr[16];
  double W[16], e[17];
  {
    int o = 0;
    for (int r = 0; r < 16; ++r) {
      off[r] = o;
      nr[r] = kJaCnt[(r < 8) ? r : (15 - r)];
      o += nr[r];
    }
    off[16] = o;
  }
  e[0] = 1.0;
  for (int r = 0; r < 16; ++r) {
    W[r] = 2.0*nr[r]*B[4*off[r] + 3];   // (the ring's GLL weight)
    e[r+1] = e[r] - W[r];
  }
  e[8] = 0.0;
  e[16] = -1.0;
  vgd_ja_amu = DvceArray1D<Real>("vet_ja_amu", 16);
  vgd_ja_g = DvceArray2D<Real>("vet_ja_g", 2, n);
  vgd_ja_up = DvceArray2D<int>("vet_ja_up", 2, n);
  vgd_ja_oi = DvceArray2D<int>("vet_ja_oi", n, 4);
  vgd_ja_ow = DvceArray2D<Real>("vet_ja_ow", n, 4);
  auto ah = Kokkos::create_mirror_view(vgd_ja_amu);
  auto gh = Kokkos::create_mirror_view(vgd_ja_g);
  auto uh = Kokkos::create_mirror_view(vgd_ja_up);
  auto oih = Kokkos::create_mirror_view(vgd_ja_oi);
  auto owh = Kokkos::create_mirror_view(vgd_ja_ow);
  for (int r = 0; r < 16; ++r) {
    ah(r) = (r == 15) ? 0.0 : (1.0 - e[r+1]*e[r+1])/W[r];
    const int N = nr[r];
    const double dp = 2.0*M_PI/N;
    for (int q = 0; q < N; ++q) {
      const int d = off[r] + q;
      const double mu = B[4*d];
      const double sz = std::sqrt(std::max(1.0 - mu*mu, 0.0));
      for (int s = 0; s < 2; ++s) {
        int u = -1;
        double pf = 0.0;
        if (N > 1) {
          // cot > 0 (s 0): flow pi -> 0; cot < 0 (s 1): flow 0 -> pi
          const bool lo = (q < N/2);
          if (s == 0) {
            u = lo ? ((q + 1 == N/2) ? -1 : (q + 1)) : ((q == N/2) ? -1 : (q - 1));
            pf = lo ? (q + 1)*dp : q*dp;
          } else {
            u = lo ? ((q == 0) ? -1 : (q - 1)) : ((q == N - 1) ? -1 : (q + 1));
            pf = lo ? q*dp : (q + 1)*dp;
          }
        }
        uh(s,d) = (u < 0) ? -1 : (off[r] + u);
        gh(s,d) = (u < 0) ? 0.0 : sz*std::fabs(std::sin(pf))/dp;
      }
      // the next ring toward mu = -1: its psi cells over this one's
      for (int x = 0; x < 4; ++x) {oih(d,x) = -1; owh(d,x) = 0.0;}
      if (r < 15) {
        const int M = nr[r+1];
        const double a0 = q*dp, a1 = (q + 1)*dp, dq = 2.0*M_PI/M;
        int x = 0;
        for (int p = 0; p < M; ++p) {
          const double ov = std::min(a1, (p + 1)*dq) - std::max(a0, p*dq);
          if (ov > 1.0e-12*dp) {
            if (x == 4) {ScFatal("ray_jiang: more than 4 overlapping psi cells");}
            oih(d,x) = off[r+1] + p;
            owh(d,x) = ov/dp;
            ++x;
          }
        }
      }
    }
  }
  Kokkos::deep_copy(vgd_ja_amu, ah);
  Kokkos::deep_copy(vgd_ja_g, gh);
  Kokkos::deep_copy(vgd_ja_up, uh);
  Kokkos::deep_copy(vgd_ja_oi, oih);
  Kokkos::deep_copy(vgd_ja_ow, owh);
  // every plain foot (both passes, every block, shell, theta row) within the band
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  ScJaSolve g0;
  g0.wb = vgd_w;
  g0.sz = pmy_pack->pmb->mb_size;
  g0.lg = vgd_lg;
  auto x1v = pmy_pack->pcoord->x1v;
  auto x1f = pmy_pack->pcoord->xx1f;
  auto dir_ = vgd_dir;
  const int nmb = pmy_pack->nmb_thispack, n1 = indcs.nx1, is = indcs.is;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, wb = vgd_w;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  int nbad = 0;
  Kokkos::parallel_reduce("vet_ja_band", Kokkos::MDRangePolicy<Kokkos::Rank<4>>(
      DevExeSpace(), {0, 0, 0, 0}, {nmb, n1, nx2, n}),
  KOKKOS_LAMBDA(const int m, const int l, const int jq, const int d, int &bad) {
    const int i = is + l, j = wb + jq;
    const bool in = (dir_(d,0) < 0.0);
    const Real r = x1v(m,i);
    // (the faces of the mesh: x1v of the ghosts, as the sweep reads them)
    // (outward: the inner face too, where a cut or the mesh's face makes l a first shell)
    for (int z = 0; z < (in ? 1 : 2); ++z) {
      const Real ru = in ? x1v(m,i+1) : ((z == 1) ? x1f(m,i) : x1v(m,i-1));
      ScJaFoot f;
      g0.Foot(m, j, dir_(d,0), dir_(d,1), dir_(d,2), r, ru, f);
      bad += (j + f.dj < 0 || j + f.dj > c2 - 2 || wb + f.dk < 0 ||
              wb + nx3 - 1 + f.dk > c3 - 2);
    }
  }, nbad);
  if (nbad > 0) {
    ScFatal("ray_jiang: " + std::to_string(nbad) + " rhumb feet beyond the band "
            "(rad_vet band width / shell spacing)");
  }
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> ray_jiang: 126 local directions on rhumb lines, Jiang's "
              << "angular flux (first-order upwind), gain "
              << (vgd_ja_lin ? "linear along the path (ray_jiang_lin)" : "held")
              << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScJaShell
//! \brief pass A: the pass's 63 directions of shell i on level lv's blocks

void RadiationVet::ScJaShell(const bool inw, const int i, const int l, const int lv) {
  ScJaTables();
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb0 = pmy_pack->nmb_thispack, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const bool lev = (lv >= 0 && vgd_nb1 > 1);
  const int nmb = lev ? (vgd_loc_lvo[lv + 1] - vgd_loc_lvo[lv]) : nmb0;
  const int nt = nmb*nx3*nx2*63;
  if (vgd_ja_x.extent_int(1) < nmb0*nx3*nx2*63) {
    vgd_ja_x = DvceArray2D<Real>("vet_ja_x", 3, nmb0*nx3*nx2*63);
  }
  ScJaSolve s;
  s.inw = inw;
  s.emi = VetBcEmit() && (vray_icut == 0) && ibc_x1min != VET_IBC_REFLECT;
  s.tbh = (ibc_x1max == VET_IBC_MARSHAK) && (iebath_x1max != 0.0);
  s.dop = cln_feedback && vray_bf.extent_int(0) > 0;
  s.lin = vgd_ja_lin;
  s.lev = (vgd_nb1 > 1);
  if (s.lev && !lev) {ScFatal("ray_jiang: several MeshBlocks along x1 need the level");}
  s.mo0 = lev ? vgd_loc_lvo[lv] : 0;
  s.mo = vgd_loc_lvm;
  s.lcv = vgd_lcv;
  s.lcb = vgd_scut;
  s.n1 = indcs.nx1;
  s.is = indcs.is;
  s.ie = indcs.ie;
  s.wb = vgd_w;
  s.nx2 = nx2;
  s.nx3 = nx3;
  s.c2 = nx2 + 2*vgd_w;
  s.c3 = nx3 + 2*vgd_w;
  s.n = vgd_n;
  s.d0 = inw ? 63 : 0;
  s.spe = cln_rslope ? 4 : 3;
  s.bko = indcs.ks - vgd_w;
  s.bjo = indcs.js - vgd_w;
  s.iemit = VetBathLo();
  s.itop = s.tbh ? iebath_x1max : 0.0;
  {
    int o = 0;
    for (int r = 0; r < 16; ++r) {
      s.off[r] = o;
      o += kJaCnt[(r < 8) ? r : (15 - r)];
    }
    s.off[16] = o;
  }
  s.dir = vgd_dir;
  s.tg = vgd_trig;
  s.sz = pmy_pack->pmb->mb_size;
  s.lg = vgd_lg;
  s.x1v = pmy_pack->pcoord->x1v;
  s.x1f = pmy_pack->pcoord->xx1f;
  s.cs = vgd_cs;
  s.bv = vray_bf;
  s.cnt = vray_cnt;
  s.xf = vgd_x1f;
  s.vi = vgd_i;
  s.tdk = ScTd();
  s.rd = ScOvReader();
  s.amu = vgd_ja_amu;
  s.gg = vgd_ja_g;
  s.ow = vgd_ja_ow;
  s.up = vgd_ja_up;
  s.oi = vgd_ja_oi;
  s.X = vgd_ja_x;
  s.si = i;
  s.sl = l;
  Kokkos::parallel_for("vet_ja_shell", ScLight(vgd_cur, 0, nt), s);
}

}  // namespace radvet
