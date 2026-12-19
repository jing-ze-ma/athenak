//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_loc_sweep.cpp
//! \brief rad_vet/ray_local = true (prototype, default off): the spherical-polar shell
//! sweep with directions fixed in each cell's own frame (rays/sc_local.hpp).
//!
//! A ray of local direction d at cell (k, j, i) is the straight line through the cell
//! centre along n = the local d in Cartesian components; its foot on the upwind shell,
//! chord and own-cell part are today's (ScRayChord, ScOvRay's foot).  The upwind
//! intensity is that of the line itself: at each of the foot's four lateral cells the
//! cell's own light interpolated in angle at the line's direction there, in the foot's
//! frame (angular advection over the segment, semi-Lagrangian: the mu and psi turns of
//! the line, both senses, are exact; only the interpolation smears), then bilinear in
//! space as today.  Inward rays and turned rays (own shell) read inward directions only:
//! every value read is final when read (inward pass, then outward), no iteration.
//! The segment (source rule, corner rule at material edges, ray_slope, ray_walk, the
//! time-dependent step, a moving gas's Gamma along the line) is today's
//! (ScSegFinish).  One thread per (block, cell, direction of the pass); the halo: dense,
//! every direction, per shell.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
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

constexpr int kLocCnt[8] = {1, 4, 6, 8, 10, 10, 12, 12};   // ring counts, pole to equator

// Gauss-Lobatto-Legendre nodes x (ascending, -1 .. 1) and weights w of np points
void ScGll(const int np, std::vector<double> &x, std::vector<double> &w) {
  const int nd = np - 1;
  auto leg = [&](const double t, double &p, double &dp) {
    double p0 = 1.0, p1 = t;
    for (int k = 2; k <= nd; ++k) {
      const double p2 = ((2.0*k - 1.0)*t*p1 - (k - 1.0)*p0)/k;
      p0 = p1;
      p1 = p2;
    }
    p = p1;
    dp = nd*(t*p1 - p0)/(t*t - 1.0);   // (interior t only)
  };
  x.assign(np, 0.0);
  w.assign(np, 0.0);
  x[0] = -1.0;
  x[nd] = 1.0;
  for (int q = 1; q < nd; ++q) {
    double t = -std::cos(M_PI*q/nd);
    for (int it = 0; it < 100; ++it) {
      double p, dp;
      leg(t, p, dp);
      const double d2 = (2.0*t*dp - nd*(nd + 1.0)*p)/(1.0 - t*t);
      const double dt = dp/d2;
      t -= dt;
      if (std::fabs(dt) < 1.0e-16) {break;}
    }
    x[q] = t;
  }
  for (int q = 1; q < nd; ++q) {   // (exact mirror pairs)
    if (q < nd - q) {
      const double a = 0.5*(x[nd - q] - x[q]);
      x[q] = -a;
      x[nd - q] = a;
    }
  }
  if (nd % 2 == 0) {x[nd/2] = 0.0;}
  for (int q = 0; q <= nd; ++q) {
    double p0 = 1.0, p1 = x[q];
    for (int k = 2; k <= nd; ++k) {
      const double p2 = ((2.0*k - 1.0)*x[q]*p1 - (k - 1.0)*p0)/k;
      p0 = p1;
      p1 = p2;
    }
    w[q] = 2.0/(nd*(nd + 1.0)*p1*p1);
  }
  for (int q = 0; q < np/2; ++q) {   // (exact mirror pairs)
    const double a = 0.5*(w[q] + w[nd - q]);
    w[q] = w[nd - q] = a;
  }
}

ScLocGrid LocGrid(const int ord, const std::vector<double> &base) {
  ScLocGrid g;
  g.ord = ord;
  int o = 0;
  for (int r = 0; r < ScLocGrid::kR; ++r) {
    const int h = (r < ScLocGrid::kIn) ? r : (ScLocGrid::kR - 1 - r);
    g.off[r] = o;
    g.nr[r] = kLocCnt[h];
    g.al[r] = std::acos(std::min(std::max(base[4*o], -1.0), 1.0));
    o += kLocCnt[h];
  }
  g.off[ScLocGrid::kR] = o;
  g.al[0] = 0.0;
  g.al[ScLocGrid::kR - 1] = M_PI;
  return g;
}

// one shell's readers of the pass: c -> (m, k, j, d0 + dd)
struct ScLocSolve {
  bool inw, emi, tbh, dop;
  int wk;
  int i, l, lcb, n1, is, ie, wb, nx2, nx3, c2, c3, n, d0, nd, spe, bko, bjo;
  Real iemit, itop;
  ScLocGrid g;
  decltype(RadiationVet::vgd_dir) dir;
  decltype(RadiationVet::vgd_trig) tg;
  decltype(MeshBlock::mb_size) sz;
  ScLG lg;
  DvceArray2D<Real> x1v, x1f;
  decltype(RadiationVet::vgd_cs) cs;
  decltype(RadiationVet::vray_bf) bv;
  decltype(RadiationVet::vray_cnt) cnt;
  decltype(RadiationVet::vgd_x1f) xf;
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK tdk;
  ScOvRd rd;

  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {
    const int d = d0 + c % nd;
    int t = c/nd;
    const int j = wb + t % nx2;
    t /= nx2;
    const int k = wb + t % nx3;
    const int m = t/nx3;
    const Real mu = dir(d,0);
    const Real st = tg(m,k-wb,j-wb,0), ct = tg(m,k-wb,j-wb,1);
    const Real sp = tg(m,k-wb,j-wb,2), cp = tg(m,k-wb,j-wb,3);
    Real nx, ny, nz;
    ScLocCart(mu, dir(d,1), dir(d,2), st, ct, sp, cp, nx, ny, nz);
    const Real r = x1v(m,i), zr = r*fabs(mu), p2 = fmax(r*r - zr*zr, 0.0);
    const Real gc = ScGam(bv, dop, m, k + bko, j + bjo, i, nx, ny, nz);
    const Real gs = 1.0/SQR(SQR(gc));
    const Real ch0 = exp(cs(m,0,k,j,i))*gc, s0 = exp(cs(m,1,k,j,i))*gs;
    Real iv, dst;
    if (inw && l == n1 - 1 && (xf(m) & 2)) {
      // top face: extrapolated S (vacuum) or the bath, attenuated (as the body kernel)
      const Real rtop = x1f(m,ie+1);
      const Real ds = sqrt(fmax(rtop*rtop - p2, 0.0)) - zr;
      const Real sbl = exp(ScLab(cs, dop, 1, m, k, j, i-1, nx, ny, nz));
      iv = ScTopInflow(ch0, ds, s0, sbl, tbh, itop);
      dst = ds;
    } else {
      int typ, iu;
      Real ds, dso;
      ScRayChord(inw, l, lcb, m, i, zr, p2, x1v, x1f, true, typ, iu, ds, dso);
      dst = (typ == 2) ? 0.0 : ds;
      // the foot and its lateral cells (index space, as ScOvRay)
      const Real xu = r*st*cp - ds*nx, yu = r*st*sp - ds*ny, zu = r*ct - ds*nz;
      const Real ru = sqrt(xu*xu + yu*yu + zu*zu);
      const Real thu = acos(fmin(fmax(zu/ru, -1.0), 1.0));
      const Real ph = lg.Ph(sz, m, k, wb);
      Real dph = atan2(yu, xu) - ph;
      dph -= 2.0*M_PI*floor((dph + M_PI)/(2.0*M_PI));
      const int sj = lg.Sj(m, wb), sk = lg.Sk(m, wb);
      const Real fj = (j + sj) + (thu - lg.Th(sz, m, j, wb))/lg.Dx2(sz, m);
      const Real fk = (k + sk) + dph/lg.Dx3(sz, m);
      int j0 = static_cast<int>(floor(fj)) - sj, k0 = static_cast<int>(floor(fk)) - sk;
      Real uj = fj - floor(fj), uk = fk - floor(fk);
      bool clp = false;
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
      if (typ == 2) {
        // the inner face: emission, or the diffusion intensity (as the body kernel)
        iv = ScInnerFace(st4, fC, i, emi, iemit, x1f(m,i), x1v(m,i), x1v(m,i+1), p2, ch0,
                         ds, s0, -1.0, 0.0, nullptr, emi ? nullptr : &cnt(3));
      } else {
        // the line's direction at the foot, in the foot's frame
        const Real stu = sin(thu), ctu = cos(thu);
        const Real spu = sin(ph + dph), cpu = cos(ph + dph);
        const Real mur = (nx*xu + ny*yu + nz*zu)/ru;
        const Real mt = nx*ctu*cpu + ny*ctu*spu - nz*stu;
        const Real mp = -nx*spu + ny*cpu;
        const Real al = atan2(sqrt(mt*mt + mp*mp), mur), ps = atan2(mp, mt);
        const bool ino = inw || (typ == 3);
        int c3s;
        const int64_t b = vi.Base(m, iu, c3s);
        Real iq[4];
        for (int e = 0; e < 4; ++e) {
          const int kk = st4.K(e), jj = st4.J(e);
          const bool act = (kk >= wb && kk < wb + nx3 && jj >= wb && jj < wb + nx2);
          const int64_t be = b + static_cast<int64_t>(n)*(kk + static_cast<int64_t>(c3s)*jj);
          iq[e] = g.At(al, ps, ino, [&](const int q) -> Real {
            return act ? vi.d(be + q) : rd(m, q, kk, jj, iu);
          });
        }
        auto fI4 = [&](const int kk, const int jj) -> Real {
          return (kk == k0) ? ((jj == j0) ? iq[0] : iq[1]) : ((jj == j0) ? iq[2] : iq[3]);
        };
        const Real ivu = st4.Interp(fI4);
        auto lin = [&](const int v) {
          return exp(st4.Interp([&](const int kk, const int jj) {
            return fC(v, kk, jj, iu);
          }));
        };
        const Real chu = lin(0), su = lin(1);
        const bool ok[4] = {true, true, true, true};
        const int iu2 = 2*iu - i;
        const int iuu = (typ == 1 && iu2 >= is && iu2 <= ie) ? iu2 : iu;
        const int id2 = 2*i - iu;
        const int idd = (typ == 1 && id2 >= is && id2 <= ie) ? id2 : i;
        // (ray_slope: the own cell's step of S toward the next shell, as the plain
        // shells' kernel)
        const Real dv = (spe == 4 && typ == 1) ?
                        ScOwnD0(cs, x1f, xf(m), 1, m, k, j, i, id2, is, ie, s0) : 0.0;
        iv = ScSegFinish(st4, fI4, fI4, fC, ok, iu, k, j, i, ivu, ivu, chu, su, ch0, s0,
                         ds, dso, true, spe, typ, l, lcb, p2, x1f(m,i), zr, 3, iuu, idd,
                         nullptr, clp ? 0 : wk, dv);
      }
    }
    vi(m,d,k,j,i) = tdk.Step(iv, ch0, dst, s0, m, d, k, j, i);
  }
};

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScLocSet
//! \brief ray_local's 126 directions (mu_r, mu_theta, mu_phi, w), local components,
//! ring by ring from mu = +1 (sc_local.hpp)

void RadiationVet::ScLocSet(std::vector<double> &d) const {
  std::vector<double> x, w;
  ScGll(ScLocGrid::kR, x, w);   // (x[15] = 1: the outward radial direction)
  d.clear();
  for (int r = 0; r < ScLocGrid::kR; ++r) {
    const int h = (r < ScLocGrid::kIn) ? r : (ScLocGrid::kR - 1 - r);
    const double mu = (r < ScLocGrid::kIn) ? x[ScLocGrid::kR - 1 - h]
                                            : -x[ScLocGrid::kR - 1 - h];
    const double wr = w[ScLocGrid::kR - 1 - h];
    const int nn = kLocCnt[h];
    const double s = (h == 0) ? 0.0 : std::sqrt(std::max(1.0 - mu*mu, 0.0));
    for (int k = 0; k < nn; ++k) {
      const double p = (k + 0.5)*2.0*M_PI/nn;
      d.push_back(mu);
      d.push_back(s*std::cos(p));
      d.push_back(s*std::sin(p));
      d.push_back(0.5*wr/nn);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSweepLoc
//! \brief one sweep of ray_local: inward pass top-down, outward bottom-up, each shell's
//! band exchanged after it (every direction)

void RadiationVet::ScSweepLoc() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n1 = indcs.nx1, is = indcs.is, lcut = vgd_scut, wb = vgd_w;
  const int nmb = pmy_pack->nmb_thispack;
  vgd_hsweep += 1;
  if (static_cast<int>(vgd_trig.extent(0)) != nmb) {
    Kokkos::realloc(vgd_trig, nmb, indcs.nx3, indcs.nx2, 4);
    auto tw_ = vgd_trig;
    const ScLG lg_ = vgd_lg;
    auto &mbsize = pmy_pack->pmb->mb_size;
    par_for("vet_loc_trig", vgd_cur, 0, nmb - 1, wb, wb + indcs.nx3 - 1, wb,
            wb + indcs.nx2 - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      const Real th = lg_.Th(mbsize, m, j, wb), ph = lg_.Ph(mbsize, m, k, wb);
      tw_(m,k-wb,j-wb,0) = sin(th);
      tw_(m,k-wb,j-wb,1) = cos(th);
      tw_(m,k-wb,j-wb,2) = sin(ph);
      tw_(m,k-wb,j-wb,3) = cos(ph);
    });
  }
  for (int pass = 0; pass < 2; ++pass) {
    const bool inw = (pass == 0);
    for (int q = 0; q < n1 - lcut; ++q) {
      const int l = inw ? (n1 - 1 - q) : (lcut + q);
      const int i = is + l;
      ScLocShell(inw, i, l);
      Kokkos::Timer th;
      vgd_hinw = inw;
      ScHalo(vgd_i, vgd_n, i, i, inw ? vgd_wsi[i] : vgd_wso[i], true);
      vgd_thalo += th.seconds();
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScLocShell
//! \brief the pass's directions of shell i on every block

void RadiationVet::ScLocShell(const bool inw, const int i, const int l) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const int wb = vgd_w, n = vgd_n;
  if (n != 126) {ScFatal("ray_local: the set is not its own 126 directions");}
  // (outward 0 .. 62, inward 63 .. 125)
  const int d0 = inw ? 63 : 0, nd = 63;
  ScLocSolve s;
  s.inw = inw;
  s.emi = VetBcEmit() && (vray_icut == 0) && ibc_x1min != VET_IBC_REFLECT;
  s.tbh = (ibc_x1max == VET_IBC_MARSHAK) && (iebath_x1max != 0.0);
  s.dop = cln_feedback && vray_bf.extent_int(0) > 0;
  s.wk = (vgd_loc_wk >= 2) ? vgd_loc_wk : (cln_walk ? 1 : 0);
  s.i = i;
  s.l = l;
  s.lcb = vgd_scut;
  s.n1 = indcs.nx1;
  s.is = indcs.is;
  s.ie = indcs.ie;
  s.wb = wb;
  s.nx2 = nx2;
  s.nx3 = nx3;
  s.c2 = nx2 + 2*wb;
  s.c3 = nx3 + 2*wb;
  s.n = n;
  s.d0 = d0;
  s.nd = nd;
  s.spe = cln_rslope ? 4 : 3;
  s.bko = indcs.ks - wb;
  s.bjo = indcs.js - wb;
  s.iemit = VetBathLo();
  s.itop = s.tbh ? iebath_x1max : 0.0;
  s.g = LocGrid(vgd_loc_ord, vgd_base);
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
  Kokkos::parallel_for("vet_loc_shell", Kokkos::RangePolicy<>(vgd_cur, 0,
                       nmb*nx3*nx2*nd), s);
}

}  // namespace radvet
