//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_strip_sph.cpp
//! \brief <rad_vet>/ray_strip on shells (spherical polar): sc_strip.cpp's sweep with the
//! pieces of near cells from the overlap tables between a shell's two x1 faces.
//!
//! vgd_i's slot s holds the light of shell s's readers on the face where it leaves the
//! shell (the lower one inward, the upper one outward), as I^n does; the cells' moments
//! are added up shell by shell in cln_s (ClosureFromSc norms them).  Light that turns in
//! a shell (in and out by its upper face) is walked in the outward pass with the other
//! strips of its reader: one time term per reader.  A
//! strip's light is booked times its area across the ray; its length is scaled, per cell
//! and direction, so that area x length sums up to the cell's volume: uniform light stays
//! exact and the books close with chi V (CONSIST).
//!
//!  called from: rays/sc_sph_sweep_shell.inc

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_strip.hpp"

namespace radvet {

namespace {
constexpr int kStripMax = 1;   // strips walked in step (GH200: one at a time is faster)
}  // namespace

//! I^n of direction d on band cell (k, j) of shell ii; false: none.  rate: q (I^n - I)
struct ScStripOld {
  ScOvRd rd;
  RadiationVet::ScTdK tdk;
  DvceArray1D<int> nb1;
  RadiationVet::ScIView vi_;
  int is, ie, wb;
  Real tq, lim, none, rnd;
  KOKKOS_INLINE_FUNCTION
  bool operator()(const int m, const int d, const int kk, const int jj, const int ii,
                  Real &v, const bool rate) const {
    bool on = true, any = false;
    Real z = 0.0;
    rd.Reads(m, d, kk, jj, [&](const ScOvAt &a, const int e, const Real wt) {
      int mb = a.b, it = ii;
      if (it < is || it > ie) {
        mb = nb1(2*mb + (it > ie));
        it = (it > ie) ? is : ie;
      }
      const int ms = (mb >= 0) ? tdk.s(mb) : -1;
      const Real y = (ms >= 0 && it >= tdk.b) ?
                     Real(tdk.a(ms,it - tdk.b,a.j - wb,a.k - wb,e)) : none;
      any = true;
      if (!(y < lim)) {
        const Real u = vi_(a.b,e,a.k,a.j,ii), c = y - u;
        // (a change at round-off is none: a tiny step's q made noise of it)
        z += wt*(rate ? ((fabs(c) > rnd*fmax(fabs(y), fabs(u))) ? tq*c : 0.0) : y);
      } else if (wt != 0.0) {
        on = rate;   // (a rate of 0: light that is taken as steady)
      }
    });
    v = z;
    return on && any;
  }
};

//! one shell's readers of one pass: what their strips read and book (ScStripSphReader)
struct ScStripSphShell {
  DvceArray1D<int> list;                   // the own readers' codes
  Kokkos::View<int64_t *, DevMemSpace> dp;
  DvceArray2D<Real> dir, thn, q, kq;       // q, kq: the donors' light, their rates
  DvceArray1D<Real> ar, cnt;
  DvceArray5D<Real> rc, bf;                // the cells' records; the shell's far light
  DvceArray5D<int64_t> sm;
  DvceArray1D<int> xf, sh;
  DvceArray2D<int> rb;
  DvceArray3D<int> rim;
  Kokkos::View<int ***, LayoutWrapper, DevMemSpace> wl;
  DualArray1D<RegionSize> mb;
  ScLG lg;
  ScOvK ov;
  ScStripOld old;
  int c0, own, n, nkj, nx2, nx3, c2, c3, wb, nrim, nt0, i, lv;
  Real rlo, rhi, rm2, dr2, tq;
  double ul, ut, us;
  bool sth, td, hold;
};

//----------------------------------------------------------------------------------------
//! \struct ScStripSphReader
//! \brief reader c (c < own: the list's, else those beside the blocks) and its strips
//! through the shell (kernel vet_stsh_walk).  ONE: a single walk with the time term
//! (ScStripTimed), PAR: bends, UP: the outward pass, GEO: the strips' lengths only; fixed
//! for the compiler, as ScStripReader's

template <bool ONE, bool PAR, bool UP, bool GEO>
struct ScStripSphReader {
  ScStripSphShell g;
  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {
    const int n = g.n, nkj = g.nkj, nx2 = g.nx2, nx3 = g.nx3, c2 = g.c2, c3 = g.c3;
    const int wb = g.wb, nrim = g.nrim;
    const Real rlo = g.rlo, rhi = g.rhi, dr2 = g.dr2;
    auto &rc = g.rc;
    int d, m, k, j, code;
    const bool me = (c < g.own);
    if (me) {
      code = g.list(g.c0 + c);
      ScShCode(code, n, nkj, nx2, wb, wb, d, m, k, j);
    } else {
      const int e = c - g.own;
      m = e/(n*nrim);
      d = (e/nrim) % n;
      const int rt = e % nrim;
      if ((g.xf(m) >> 3) != g.lv) {return;}
      code = (g.rb(m,1) + rt)*n + d;
      const int cell = g.rim(g.rb(m,0),d,rt);
      if (cell < 0) {return;}
      k = cell/c2;
      j = cell % c2;
    }
    const Real nx = g.dir(d,0), ny = g.dir(d,1), nz = g.dir(d,2);
    // the reader's centre on its far face, the chords to it from the near face
    // (0) and of the light that turns, from the upper one (1)
    const Real th = g.sth ? g.thn(m,j) : g.lg.Th(g.mb, m, j, wb);
    const Real ph = g.lg.Ph(g.mb, m, k, wb);
    const Real st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
    const Real rf = UP ? rhi : rlo;
    const Real zf = rf*(nx*st*cp + ny*st*sp + nz*ct);
    const Real p2 = fmax(rf*rf - zf*zf, 0.0);
    constexpr int NP = UP ? 2 : 1;   // (the inward pass: the upper face's alone)
    ScStripPath path[NP];
    for (int t = 0; t < NP; ++t) {
      const Real rn = (UP && t == 0) ? rlo : rhi;
      const Real zn = sqrt(fmax(rn*rn - p2, 0.0));
      const Real z0 = (UP && t == 0) ? zn : -zn;
      const Real len = fmax(zf - z0, 1.0e-12*rhi);
      path[t].len = len;
      path[t].xa = (p2 + z0*z0 - g.rm2)/dr2;
      path[t].xb = 2.0*z0*len/dr2;
      path[t].xc = len*len/dr2;
      // (the foot: its place in the band's indices)
      const Real xu = rf*st*cp - len*nx, yu = rf*st*sp - len*ny;
      const Real tu_ = atan2(sqrt(xu*xu + yu*yu), rf*ct - len*nz);
      Real dph = ph - atan2(yu, xu);
      dph -= 2.0*M_PI*floor((dph + M_PI)/(2.0*M_PI));
      path[t].fk = dph/g.lg.Dx3(g.mb, m);
      path[t].fj = g.sth ? (j - ScThFj(g.thn, m, j, tu_, c2))
                         : (th - tu_)/g.lg.Dx2(g.mb, m);
    }
    const Real ap = rf*rf*g.ar(code + g.sh(m));   // (its area across the ray)
    auto in = [&](const int kk, const int jj) {
      return kk >= wb && kk < wb + nx3 && jj >= wb && jj < wb + nx2;
    };
    auto add = [&](const int e, const int kk, const int jj, const Real v,
                   const double un) {
      if (!Kokkos::isfinite(v)) {
        Kokkos::atomic_add(&g.cnt(2), 1.0);
        return;
      }
      Kokkos::atomic_add(&g.sm(m,d,e,kk-wb+1,jj-wb+1),
                         static_cast<int64_t>(Kokkos::round(v/un)));
    };
    // the reader's old light; none beyond the mesh: the strips keep their rate
    ScStripTime tt;
    const bool dom = (g.wl(m,k,j) != 3);
    if (g.td && !GEO) {
      tt.q = g.tq;
      tt.hold = g.hold;
      tt.known = dom && g.old(m, d, k, j, g.i, tt.g, false);
    }
    ScStripRay a[kStripMax];
    int na = 0;
    auto go = [&](const Real kf, const Real ad, const bool book, Real *u) {
      ScStripWalk<kStripMax, NP, ONE, PAR, true>(a, path, kf, ad, book,
        [&](const int kk, const int jj) {
          ScStripCell u{0.0, 0.0, 0.0, 0.0, 0.0};
          if (GEO || kk < 0 || kk >= c3 || jj < 0 || jj >= c2) {return u;}
          u = ScStripCell{rc(m,d,kk,jj,0), rc(m,d,kk,jj,1), rc(m,d,kk,jj,2),
                          rc(m,d,kk,jj,3), rc(m,d,kk,jj,4)};
          if (PAR) {
            u.bx = rc(m,d,kk,jj,5);
            u.bj = rc(m,d,kk,jj,6);
            u.bk = rc(m,d,kk,jj,7);
          }
          return u;
        },
        [&](const int kk, const int jj, const Real v, const Real ln) {
          if (!in(kk, jj)) {return;}
          if (GEO) {add(1, kk, jj, ap*ln, g.ul);} else {add(0, kk, jj, ap*v, g.ut);}
        },
        [&](const int e, const int sg, const int kk, const int jj, const Real v) {
          if (!GEO && (in(kk, jj) || in(kk + (e ? sg : 0), jj + (e ? 0 : sg)))) {
            add(2 + 2*e + (sg > 0), kk, jj, ap*v, g.us);
          }
        },
        [&](const int, const int, const int, const int) {return false;});
      ScStripSums(a, u);
      for (int e = 0; e < kStripMax; ++e) {a[e].use = a[e].on = false;}
      na = 0;
    };
    auto strips = [&](const Real kf, const Real ad, const bool book, Real *u) {
      for (int e = 0; e < 5; ++e) {u[e] = 0.0;}
      g.ov.Each(code, m, g.i, [&](const int o, const Real w, const Real yy,
                                  const Real zz) {
        const int64_t b = g.dp(o);
        const int kd = (b >> 10) & 0x3fff, jd = (b >> 24) & 0x3fff;
        auto at = [&](const DvceArray2D<Real> &v) {
          return v(o,0) + (yy - 0.5)*v(o,1) + (zz - 0.5)*v(o,2);
        };
        const Real v = GEO ? 0.0 : at(g.q);
        const bool turned = (UP && o >= g.nt0);
        const Real r = (g.td && !GEO && !g.hold) ? at(g.kq) : 0.0;
        const bool far = (g.td && !GEO) ? dom : true;
        for (int e = 0; e < kStripMax; ++e) {   // (no index into a known at run time)
          if (e != na) {continue;}
          a[e].Set(v, w, yy, zz, kd, jd, k - kd, j - jd, turned);
          a[e].Rate(r, far);
        }
        if (++na == kStripMax) {go(kf, ad, book, u);}
      });
      if (na > 0) {go(kf, ad, book, u);}
    };
    Real tail;
    const Real x = ScStripTimed<ONE>(tt, tail, strips);
    if (tail != 0.0 && in(k, j)) {add(0, k, j, ap*tail, g.ut);}
    if (me && !GEO) {
      g.bf(m,d,0,k-wb,j-wb) = x;
    }
  }
};

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScStripShells
//! \brief one sweep (inward, then outward); the lists of readers and the tables are made

void RadiationVet::ScStripShells() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, n1 = indcs.nx1, wb = vgd_w;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb, nkj = nx3*nx2, nlv = vgd_nb1;
  if (global_variable::nranks > 1) {ScFatal("ray_strip on shells: one rank only");}
  if (vgd_pol || pm->layered) {
    ScFatal("ray_strip on shells: no poles, 2:1 layers yet");
  }
  if (ibc_x1min == VET_IBC_REFLECT || ibc_x1max == VET_IBC_REFLECT || nx3 == 1) {
    ScFatal("ray_strip on shells: no reflecting x1 face, no axisymmetry yet");
  }
  ScOverlap &T = *vgd_ov;
  const int nrim = T.nrim, nt0 = T.nd[1][0];
  auto cv_ = vgd_cs;
  auto vi_ = vgd_i;
  auto dir_ = vgd_dir;
  auto xf_ = vgd_x1f;
  auto wl_ = vgd_wall;
  auto mr_ = vgd_mrt;
  auto thn_ = vgd_thn;
  auto x1v = pmy_pack->pcoord->x1v, x1f = pmy_pack->pcoord->xx1f;
  auto cs = cln_s;
  auto cnt = vray_cnt;
  auto &mbsize = pmy_pack->pmb->mb_size;
  const ScLG lg_ = vgd_lg;
  const bool dop = ScDop(), par = cln_strip_par, sth = vgd_sth, one = cln_strip_one;
  const ScOvRd rd = ScOvReader();
  const ScTdK tdk = ScTd();
  const bool hold = (tdk.q < 0.0);   // (as ScStripSweep's: the closure of I^n itself)
  const Real tq = fabs(tdk.q), lim = TdLim(), none = TdNone();
  const SolveArgs x = MakeArgs();
  const int og = indcs.js - wb, ok = indcs.ks - wb, f0 = FiSlot(false);
  auto ar_ = T.ar;
  auto sh_ = T.sh;
  auto rim_ = T.rim;
  auto rb_ = T.rb;
  auto q_ = T.q;
  auto mc_ = T.mc;
  const int kb = KpSlot(x.cub);
  const bool mom = !vgd_tdnm;   // (an accept's sweep: the closure in use is kept)
  auto bv_ = vray_bf;
  auto x2c = pmy_pack->pcoord->x2v, x3c = pmy_pack->pcoord->x3v;
  par_for("vet_stsh_zero", DevExeSpace(), 0, mom ? nmb - 1 : -1, indcs.ks, indcs.ke,
          indcs.js, indcs.je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int q = 0; q < 4; ++q) {
      cs(m,CLN_F2+q,k,j,i) = cs(m,CLN_FX+q,k,j,i) = cs(m,CLN_F3+q,k,j,i) = 0.0;
    }
    for (int q = 0; q < f0 + CLN_NFI; ++q) {
      if (q >= f0 || CellMoment(q, kb)) {cs(m,q,k,j,i) = 0.0;}
    }
  });
  // a bath's entering flux, of the facets the strips enter by (ScHalfSumSet's: of the
  // cell's centre), so that uniform light has no net flux in the end cells
  auto hin = vgd_hin;
  par_for("vet_stsh_hin", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    Real u[2] = {0.0, 0.0};
    for (int d = 0; d < n; ++d) {
      u[ScInward(mr_.a(m,k,j,d)) ? 1 : 0] += dir_(d,3)*
                                             ar_(((m*nkj + k*nx2 + j)*n + d) + sh_(m));
    }
    const int kc = k + wb + ok, jc = j + wb + og;
    hin(m,kc,jc,0) = u[0]*SQR(x1f(m,is))/x.area[0](m,kc,jc,is);
    hin(m,kc,jc,4) = u[1]*SQR(x1f(m,ie+1))/x.area[0](m,kc,jc,ie+1);
  });
  // the ray cut: each level's own one (ScCutSet; n1: not swept), its lowest swept level
  auto cut = [&](const int lv) {return (nlv > 1) ? vgd_lcl[lv] : vgd_scut;};
  int lv0 = 0;
  while (lv0 < nlv - 1 && cut(lv0) >= n1) {++lv0;}
  const bool emi = VetBcEmit() && vray_icut == 0;
  const Real iemit = VetBathLo();
  const Real itop = (ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0;
  // a bound of all light of the sweep and the largest cell's solid angle
  Real top = fmax(itop, fabs(iemit)), om = 0.0;
  {
    Real a = 0.0, b = 0.0;
    Kokkos::parallel_reduce("vet_stsh_max", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*n1*nkj),
    KOKKOS_LAMBDA(const int t, Real &u, Real &v) {
      const int i = is + t % n1, j = wb + (t/n1) % nx2, k = wb + (t/(n1*nx2)) % nx3;
      const int m = t/(n1*nkj);
      u = fmax(u, exp(cv_(m,1,k,j,i)));
      v = fmax(v, x.area[0](m,k+ok,j+og,i)/SQR(x1f(m,i)));
    }, Kokkos::Max<Real>(a), Kokkos::Max<Real>(om));
    if (tq > 0.0 && tdk.a.size() > 0) {
      auto g = tdk.a;
      const int64_t e1 = g.extent(1), e2 = g.extent(2), e3 = g.extent(3);
      const int64_t e4 = g.extent(4), e0 = g.extent(0);
      Kokkos::parallel_reduce("vet_stsh_maxt",
          Kokkos::RangePolicy<DevExeSpace, Kokkos::IndexType<int64_t>>(DevExeSpace(), 0,
                                                                  e0*e1*e2*e3*e4),
      KOKKOS_LAMBDA(const int64_t t, Real &u) {
        const Real v = g(t/(e1*e2*e3*e4),(t/(e2*e3*e4)) % e1,(t/(e3*e4)) % e2,
                         (t/e4) % e3,t % e4);
        u = (v < lim) ? u : fmax(u, fabs(v));
      }, Kokkos::Max<Real>(b));
    }
    top = 4.0*fmax(fmax(top, a), b);   // (4: as ScStripSweep's)
  }
  if (!(top > 0.0)) {top = 1.0;}
  // arrays of one shell: sums (0 length x I, 1 length, 2..5 light out by the side e in
  // the sense s at 2 + 2 e + (s > 0)), cell means, far light, the cells as a direction
  // sees them (the record: chi, S, its line | its bends), the donors' rates
  const bool td = (tq > 0.0);
  const int nr = par ? 8 : 5;
  if (vgd_shs.extent_int(0) != nmb || vgd_shs.extent_int(1) != n) {
    vgd_shs = DvceArray5D<int64_t>("vet_stsh_sum", nmb, n, 6, nx3 + 2, nx2 + 2);
    vgd_shm = DvceArray5D<Real>("vet_stsh_buf", nmb, n, 1, nx3, nx2);
    vgd_shr = DvceArray5D<Real>("vet_stsh_rec", nmb, n, c3, c2, nr);
    vgd_shc = DvceArray5D<Real>("vet_stsh_cell", nmb, 11, c3, c2, 1);
  }
  if (vgd_shk.extent_int(0) < T.q.extent_int(0)) {
    vgd_shk = DvceArray2D<Real>("vet_stsh_rate", T.q.extent(0), 3);
  }
  auto sm = vgd_shs;
  auto bf = vgd_shm;   // (the shell's far light)
  auto kq = vgd_shk;
  auto rc = vgd_shr;
  const std::vector<double> rad = ScOvRadii();   // (the mesh's faces)
  if (T.zn.empty()) {   // (the shells' ratios, by the first one from the top that has it)
    std::vector<double> z;
    T.zn.assign(nlv*n1, 0);
    for (int g = nlv*n1 - 1; g >= 0; --g) {
      const double v = rad[g+1]/rad[g];
      auto f = std::find_if(z.begin(), z.end(), [&](const double u) {
        return std::fabs(u/v - 1.0) <= 1.0e-13;
      });
      T.zn[g] = static_cast<int>(f - z.begin());
      if (f == z.end()) {z.push_back(v);}
    }
    T.zd.assign(z.size()*nlv, false);
    T.zs = DvceArray4D<Real>(Kokkos::view_alloc(Kokkos::WithoutInitializing,
                                                "vet_stsh_scale"),
                             z.size()*nmb, n, nx3, nx2);
    T.zi = DvceArray4D<Real>("vet_stsh_share", z.size()*nmb, n, nx3, nx2);
    if (global_variable::my_rank == 0 && cln_verbose > 0) {
      std::cout << "<rad_vet> ray_strip: the paths' scale for " << z.size()
                << " ratios of radii, " << 2*T.zs.size()*sizeof(Real)/1048576.0
                << " MiB on rank 0" << std::endl;
    }
  }
  auto zs = T.zs;
  auto zi = T.zi;
  auto cl = vgd_shc;
  DvceArray1D<int> nb1("vet_stsh_nb", 2*nmb);
  {
    auto h = Kokkos::create_mirror_view(nb1);
    for (int q = 0; q < 2*nmb; ++q) {
      h(q) = (vgd_x1nb[q] < 0) ? -1 : vgd_x1nb[q] - pmy_pack->gids;
    }
    Kokkos::deep_copy(nb1, h);
  }
  // the time term's rate at the donors (ScOvFoot's lists) of pass p, from slot iu:
  // q (I^n - I), with its limited slopes; what enters by a mesh end: steady
  auto gj_ = T.gj;
  const int gj0 = T.gj0;
  const ScStripOld old{rd, tdk, nb1, vi_, is, ie, wb, tq, lim, none,
                       64.0*std::numeric_limits<Real>::epsilon() + 4.0*kRayRound};
  auto rates = [&](const int p, const bool turn, const int iu, const int lv) {
    if (!td || hold) {return;}
    auto dl_ = T.dlv[turn ? 2 : p][lv];
    auto dp_ = T.dp[p];
    par_for("vet_stsh_rate", DevExeSpace(), 0, T.dln[turn ? 2 : p][lv] - 1,
    KOKKOS_LAMBDA(const int u) {
      const int c = dl_(u);
      const int64_t b = dp_(c);
      const int d = b & 0x3ff, k = (b >> 10) & 0x3fff, j = (b >> 24) & 0x3fff;
      const int m = mc_(lv,(b >> 38) & 0xffff);
      Real v[5] = {0.0};
      old(m, d, k, j, iu, v[0], true);
      kq(c,0) = v[0];
      kq(c,1) = kq(c,2) = 0.0;
      if (!((b >> 60) & 1)) {return;}
      for (int f = 1; f < 5; ++f) {
        old(m, d, k + ((f == 1) ? -1 : (f == 2)), j + ((f == 3) ? -1 : (f == 4)), iu,
            v[f], true);
      }
      for (int a = 1; a < 5; a += 2) {   // (ScOvOneSide's, of either sign)
        const bool lo = (b >> (54 + a - 1)) & 1, hi = (b >> (54 + a)) & 1;
        if (!lo) {v[a] = hi ? 2.0*v[0] - v[a+1] : v[0];}
        if (!hi) {v[a+1] = lo ? 2.0*v[0] - v[a] : v[0];}
      }
      kq(c,1) = ScStripMc(v[3], v[0], v[4], sth ? gj_(lg_.o(m,0) + j - wb + gj0) : 0.5);
      kq(c,2) = ScStripMc(v[1], v[0], v[2]);
    });
  };
  for (int pass = 0; pass < 2; ++pass) {
    const bool inw = (pass == 0);
    vgd_hinw = inw;
    for (int s = 0; s < nlv; ++s) {
      const int lv = inw ? (nlv - 1 - s) : s, lc = cut(lv);
      if (lc >= n1) {continue;}
      vgd_hlv = lv;
      vgd_hnext[3] = lv;
      // (the level before's last far face to the ghost)
      if (inw ? (s > 0) : (lv > lv0)) {ScX1Hand(!inw);}
      // the light that enters by the mesh's end
      // (at the ray cut: the diffusion intensity of the first two shells above it)
      const int ib = is + lc, ig = inw ? (ie + 1) : (ib - 1);
      if (inw ? (s == 0) : (lv == lv0)) {
        par_for("vet_stsh_in", DevExeSpace(), 0, nmb - 1, 0, n - 1, wb, wb + nx3 - 1, wb,
                wb + nx2 - 1,
        KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
          if ((xf_(m) >> 3) != lv) {return;}
          const Real mr = mr_.a(m,k-wb,j-wb,d);
          if (inw || emi || !(mr > 0.0)) {
            vi_(m,d,k,j,ig) = inw ? itop : iemit;
            return;
          }
          const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
          const ScSt4 st{k, k, j, j, 0.0, 0.0};
          auto fC = [&](const int c, const int kk, const int jj, const int ii) {
            return ScLab(cv_, dop, c, m, kk, jj, ii, nx, ny, nz);
          };
          Real v = 0.0;
          ScInnerFace(st, fC, ib, false, 0.0, x1f(m,ib), x1v(m,ib), x1v(m,ib+1), 0.0,
                      exp(fC(0, k, j, ib)), 0.0, exp(fC(1, k, j, ib)), mr, 0.0, &v);
          vi_(m,d,k,j,ig) = v;
        });
      }
      if (!inw && nlv > 1 && lv == nlv - 1) {   // (ScX1Hand wrote over the top's ghost)
        par_for("vet_stsh_top", DevExeSpace(), 0, nmb - 1, 0, n - 1, wb, wb + nx3 - 1, wb,
                wb + nx2 - 1,
        KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
          if ((xf_(m) >> 3) == lv) {vi_(m,d,k,j,ie+1) = itop;}
        });
      }
      for (int q = 0; q < n1 - lc; ++q) {
        const int l = inw ? (n1 - 1 - q) : (lc + q), i = is + l;
        const int in = inw ? (i + 1) : (i - 1);
        const Real rlo = rad[lv*n1+l], rhi = rad[lv*n1+l+1];
        // the integers' units, one per shell: light x area, length x area (x light)
        const double ua = 4096.0*rhi*rhi*om/4.6e18, ul = 16.0*rhi*rhi*om*
                          2.0*std::sqrt(rhi*rhi - rlo*rlo)/4.6e18;
        const double ut = ul*top, us = ua*top;
        const Real rm2 = 0.5*(rhi*rhi + rlo*rlo), dr2 = rhi*rhi - rlo*rlo;
        // the strips of pass p's readers (geo: their lengths only).  Readers c < own: the
        // list's, else those beside the blocks
        auto walk = [&](const int p, const bool geo) {
          const int c0 = vgd_shlv[p][lv];
          const int own = vgd_shlv[p][lv+1] - c0;
          const ScOvK ov = T.Get(p);
          auto L_ = vgd_shl[p];
          auto dp_ = T.dp[p];
          const ScStripSphShell g{L_, dp_, dir_, thn_, q_, kq, ar_, cnt, rc, bf, sm, xf_,
              sh_, rb_, rim_, wl_, mbsize, lg_, ov, old, c0, own, n, nkj, nx2, nx3,
              c2, c3, wb, nrim, nt0, i, lv, rlo, rhi, rm2, dr2, tq, ul, ut, us, sth, td,
              hold};
          const Kokkos::RangePolicy<> all(DevExeSpace(), 0, own + nmb*n*nrim);
          if (geo) {
            if (p == 0) {
              Kokkos::parallel_for("vet_stsh_geo", all,
                                   ScStripSphReader<false, false, false, true>{g});
            } else {
              Kokkos::parallel_for("vet_stsh_geo", all,
                                   ScStripSphReader<false, false, true, true>{g});
            }
            return;
          }
          ScStripPick(one && td && !hold, par, p == 1, [&](auto o1, auto p1, auto t1) {
            constexpr bool O = decltype(o1)::value, P = decltype(p1)::value;
            Kokkos::parallel_for("vet_stsh_walk", all,
                                 ScStripSphReader<O, P, decltype(t1)::value, false>{g});
          });
        };
        vgd_cur = DevExeSpace();
        // the lengths of every strip that crosses a cell in either pass, then their scale
        // (geometry alone, the same for all shells of one ratio of radii: made once per
        // set and kept with its tables)
        const int z0 = T.zn[lv*n1+l]*nmb;
        if (!T.zd[T.zn[lv*n1+l]*nlv + lv]) {
          T.zd[T.zn[lv*n1+l]*nlv + lv] = true;
          Kokkos::deep_copy(DevExeSpace(), sm, 0);
          walk(0, true);
          par_for("vet_stsh_share", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, nx3 - 1, 0,
                  nx2 - 1,
          KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
            if ((xf_(m) >> 3) == lv) {zi(z0+m,d,k,j) = ul*sm(m,d,1,k+1,j+1);}
          });
          walk(1, true);
          par_for("vet_stsh_scale", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, nx3 - 1, 0,
                  nx2 - 1,
          KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
            if ((xf_(m) >> 3) != lv) {return;}
            const double v = ul*sm(m,d,1,k+1,j+1);
            zs(z0+m,d,k,j) = (v > 0.0) ? x.vol(m,k+wb+ok,j+wb+og,i)/v : 1.0;
            zi(z0+m,d,k,j) = (v > 0.0) ? zi(z0+m,d,k,j)/v : 1.0;
          });
        }
        // the shell's cells with the band: chi, S, its line | parabola; the gas's beta
        par_for("vet_stsh_cell", DevExeSpace(), 0, nmb - 1, 0, c3 - 1, 0, c2 - 1,
        KOKKOS_LAMBDA(const int m, const int k, const int j) {
          if ((xf_(m) >> 3) != lv) {return;}
          auto dark = [&](const int kk, const int jj) {
            const int w = wl_(m,kk,jj);
            return w == 3 || w >= 8;
          };
          if (dark(k, j)) {
            for (int c = 0; c < 11; ++c) {cl(m,c,k,j,0) = 0.0;}
            return;
          }
          const Real s0 = exp(cv_(m,1,k,j,i)), c0 = exp(cv_(m,0,k,j,i));
          const Real r = x1v(m,i), st = fabs(sin(sth ? thn_(m,j) :
                                                 lg_.Th(mbsize, m, j, wb)));
          auto wj = [&](const int jj) {   // (a cell's width along theta)
            if (!sth) {return r*lg_.Dx2(mbsize, m);}
            const int a = Kokkos::max(jj - 1, 0), b = Kokkos::min(jj + 1, c2 - 1);
            return r*(thn_(m,b) - thn_(m,a))/(b - a);
          };
          const Real d2 = wj(j), d3 = r*st*lg_.Dx3(mbsize, m);
          auto nb = [&](const int kk, const int jj, const Real d, const Real w) {
            const bool on = kk >= 0 && kk < c3 && jj >= 0 && jj < c2 && !dark(kk, jj);
            if (!on) {return ScStripNb{s0, d, 0.0, false};}
            return ScStripNb{exp(cv_(m,1,kk,jj,i)), d, w*exp(cv_(m,0,kk,jj,i)), true};
          };
          const ScStripNb jl = nb(k, j-1, d2, (j > 0) ? wj(j-1) : d2);
          const ScStripNb jh = nb(k, j+1, d2, (j < c2 - 1) ? wj(j+1) : d2);
          const ScStripNb kl = nb(k-1, j, d3, d3), kh = nb(k+1, j, d3, d3);
          const bool lo = !(i == is && (xf_(m) & 1)), hi = !(i == ie && (xf_(m) & 2));
          const Real w = x1f(m,i+1) - x1f(m,i);
          auto nx = [&](const bool on, const int ii) {
            if (!on) {return ScStripNb{s0, w, 0.0, false};}
            return ScStripNb{exp(cv_(m,1,k,j,ii)), fabs(x1v(m,i) - x1v(m,ii)),
                             exp(cv_(m,0,k,j,ii))*(x1f(m,ii+1) - x1f(m,ii)), true};
          };
          const ScStripNb nl = nx(lo, i - 1), nh = nx(hi, i + 1);
          Real g[3] = {ScStripLine(s0, w, nl, nh, true),
                       ScStripLine(s0, d2, jl, jh, false),
                       ScStripLine(s0, d3, kl, kh, false)}, b[3] = {0.0, 0.0, 0.0};
          if (par) {
            b[0] = ScStripBend(s0, c0*w, nl, nh, g[0]);
            b[1] = ScStripBend(s0, c0*d2, jl, jh, g[1]);
            b[2] = ScStripBend(s0, c0*d3, kl, kh, g[2]);
            const Real z = -(ScStripLow(g[0], b[0]) + ScStripLow(g[1], b[1]) +
                             ScStripLow(g[2], b[2]));
            const Real f = (z > s0) ? s0/z : 1.0;
            for (int c = 0; c < 3; ++c) {
              g[c] *= f;
              b[c] *= f;
            }
          }
          cl(m,0,k,j,0) = c0;
          cl(m,1,k,j,0) = s0;
          for (int c = 0; c < 3; ++c) {
            cl(m,2+c,k,j,0) = g[c];
            cl(m,5+c,k,j,0) = b[c];
            cl(m,8+c,k,j,0) = dop ? cv_(m,2+c,k,j,i) : 0.0;
          }
        });
        // the cells as each direction sees them (ScStripSweep's, over the walls' maps)
        par_for("vet_stsh_rec", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, c3 - 1, 0, c2 - 1,
        KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
          if ((xf_(m) >> 3) != lv) {return;}
          Real g = 1.0;
          if (dop) {
            g = exp(ScLnGam(dir_(d,0), dir_(d,1), dir_(d,2), cl(m,8,k,j,0), cl(m,9,k,j,0),
                            cl(m,10,k,j,0)));
          }
          const Real f = 1.0/SQR(SQR(g));
          Real u[8];
          u[0] = cl(m,0,k,j,0)*g;
          for (int e = 1; e < 8; ++e) {u[e] = f*cl(m,e,k,j,0);}
          // (chi times the paths' scale: the walk reads nothing else of the cell)
          Real z = 0.0;
          if (wl_(m,k,j) != 3) {
            rd.Reads(m, d, k, j, [&](const ScOvAt &a, const int e, const Real wt) {
              z += wt*zs(z0+a.b,e,a.k-wb,a.j-wb);
            });
          }
          if (z > 0.0) {u[0] *= z;}
          for (int e = 0; e < nr; ++e) {rc(m,d,k,j,e) = u[e];}
        });
        Kokkos::deep_copy(DevExeSpace(), sm, 0);
        par_for("vet_stsh_far0", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, nx3 - 1, 0,
                nx2 - 1,
        KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
          bf(m,d,0,k,j) = 0.0;
        });
        if (!inw) {   // (the turned light's donors)
          ScOvFoot(false, i, i + 1, true);
          rates(1, true, i + 1, lv);
        }
        ScOvFoot(inw, i, in);
        rates(pass, false, in, lv);
        walk(pass, false);
        // the cells' means (both passes' parts) and the face sums
        const bool ent = !inw && vray_icut > 0 && lv == lv0 && l == lc;
        par_for("vet_stsh_sum", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1,
        KOKKOS_LAMBDA(const int m, const int k, const int j) {
          if ((xf_(m) >> 3) != lv) {return;}
          const int kc = k + wb + ok, jc = j + wb + og;
          const Real al = x.area[0](m,kc,jc,i), ah = x.area[0](m,kc,jc,i+1);
          Real q1[4] = {0.0}, q2[2][4] = {{0.0}, {0.0}}, hp[3] = {0.0}, hm[3] = {0.0};
          const RayFrame fr(x, x2c, x3c, m, kc, jc, i);
          RaySums u;
          const Real s0 = cl(m,1,k+wb,j+wb,0);
          for (int d = 0; d < n; ++d) {
            const Real w = dir_(d,3);
            auto get = [&](const int e, const int kk, const int jj) {
              return ScPos(static_cast<Real>(us*sm(m,d,e,kk+1,jj+1)));
            };
            const Real mean = ScPos(static_cast<Real>(ut*sm(m,d,0,k+1,j+1)))*
                              zs(z0+m,d,k,j)/x.vol(m,kc,jc,i);
            // (C1: this pass's light against its share of the cell's paths times S)
            const Real sh = inw ? zi(z0+m,d,k,j) : (1.0 - zi(z0+m,d,k,j));
            const Real nv[3] = {dir_(d,0), dir_(d,1), dir_(d,2)};
            u.Add(fr, nv, w*mean, w*fabs(mean - sh*s0*ScGam4(bv_, dop, m, kc, jc, i,
                                                             nv[0], nv[1], nv[2])),
                  kb, true);
            auto put = [&](Real *v, const Real f) {
              v[0] += f;
              for (int c = 0; c < 3; ++c) {v[1+c] += f*dir_(d,c);}
            };
            for (int e = 0; e < 2; ++e) {
              const Real u = w*get(3 + 2*e, k, j), v = w*get(2 + 2*e, k, j);
              hp[1+e] += u/x.area[1+e](m,kc+e,jc+1-e,i);
              hm[1+e] -= v/x.area[1+e](m,kc,jc,i);
              put(q2[e], w*get(3 + 2*e, k - e, j - 1 + e) - v);
            }
            const bool ro = ScInward(mr_.a(m,k,j,d));   // (an inward reader)
            const Real a = ar_(((m*nkj + k*nx2 + j)*n + d) + sh_(m));
            if (ro == inw) {
              const Real f = w*a*((inw ? rlo*rlo : rhi*rhi))*ScPos(bf(m,d,0,k,j));
              if (inw) {
                hm[0] -= f/al;
                put(q1, -f);
              } else {
                hp[0] += f/ah;
                put(q1, w*a*rlo*rlo*ScPos(vi_(m,d,k+wb,j+wb,i-1)));
              }
            }
          }
          if (!mom) {return;}
          for (int c = 0; c < f0; ++c) {
            if (CellMoment(c, kb)) {cs(m,c,kc,jc,i) += u.q[c];}
          }
          const Real ph = x.sph ? lg_.Ph(mbsize, m, k + wb, wb) : 0.0;
          const Real tc = sth ? thn_(m,j+wb) : lg_.Th(mbsize, m, j + wb, wb);
          auto proj = [&](const Real t, const Real p, const Real ar, const Real *v,
                          const int f) {
            Real e[3][3];
            if (!(ar > 0.0)) {return;}
            LocalBasis(t, p, e);
            cs(m,f,kc,jc,i) += v[0]/ar;
            for (int b = 0; b < 3; ++b) {
              cs(m,f+1+b,kc,jc,i) += (e[b][0]*v[1] + e[b][1]*v[2] + e[b][2]*v[3])/ar;
            }
          };
          proj(tc, ph, al, q1, CLN_FX);
          proj(x.x2f(m,jc), ph, x.area[1](m,kc,jc,i), q2[0], CLN_F2);
          proj(tc, ph - 0.5*lg_.Dx3(mbsize, m), x.area[2](m,kc,jc,i), q2[1], CLN_F3);
          for (int c = 0; c < 3; ++c) {
            cs(m,f0+2*c,kc,jc,i) += hm[c];
            cs(m,f0+2*c+1,kc,jc,i) += hp[c];
          }
          // (the cell below the ray cut gives by its upper face what the strips take)
          const int mb = (i > is) ? m : nb1(2*m);
          if (ent && mb >= 0) {
            cs(mb,f0+1,kc,jc,(i > is) ? i - 1 : ie) = q1[0]/al;
          }
        });
        par_for("vet_stsh_far", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, nx3 - 1, 0,
                nx2 - 1,
        KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
          if ((xf_(m) >> 3) != lv) {return;}
          if (ScInward(mr_.a(m,k,j,d)) == inw) {vi_(m,d,k+wb,j+wb,i) = bf(m,d,0,k,j);}
        });
      }
    }
  }
}

}  // namespace radvet
