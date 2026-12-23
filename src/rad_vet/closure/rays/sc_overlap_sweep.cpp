//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_overlap_sweep.cpp
//! \brief ray_foot = overlap: the sweep's kernel of the plain shells (all but a pass's
//! first one).
//!
//! A ray's chord and upwind stencil come from the shell's own radii (ScOvRay,
//! sc_sph_sweep_body.inc's formulas): any increasing radii.  ln chi, ln S of the shells
//! around lie packed by cell, the cell's own chi, S and Gamma's parts are made once per
//! cell.  In shells with a material edge the rays that need the corner rule go to the
//! list vgd_edl, run by the general kernel.

#include <algorithm>
#include <climits>
#include <cmath>
#include <type_traits>
#include <vector>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_edge.hpp"
#include "rad_vet/closure/rays/sc_jlx_kern.hpp"
#include "rad_vet/closure/rays/sc_jlx.hpp"
#include "rad_vet/closure/rays/sc_booklite.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"

namespace radvet {

namespace {
// the geometry of reader (d, m, k, j) in plain shell i, as sc_sph_sweep_body.inc's; false
// for a ray of the other pass.  typ: 1 from shell iu, 3 turned (iu = i)
struct ScOvGm {
  int typ, iu, j0, k0;
  Real mr, ds, dso, zr, p2, uj, uk;
  Real nx, ny, nz, ir;   // (the reader's Cartesian n; ray_jiang_lean: the path factor Lr/ds)
  Real cot;              // (ray_jiang_lean: the chord's cot theta, ScJlx::Wrap)
};
struct ScOvNoChart {static constexpr bool on = false;};
struct ScOvRay {
  bool inw;
  int wb;
  DvceArray2D<Real> x1v, x1f;
  decltype(RadiationVet::vgd_dir) dir;
  decltype(RadiationVet::vgd_trig) tg;
  decltype(MeshBlock::mb_size) sz;
  ScLG lg;
  ScJlx jx;   // (ray_jiang_lean: d at its local index, n the cell's; the pass by mu's sign)

  // (JL: ray_jiang_lean at compile time, so that today's kernel holds none of it)
  KOKKOS_INLINE_FUNCTION
  bool operator()(const int d, const int m, const int k, const int j, const int i,
                  ScOvGm &g) const {
    return jx.on ? Geo<true>(d, m, k, j, i, g) : Geo<false>(d, m, k, j, i, g);
  }
  template <bool JL>
  KOKKOS_INLINE_FUNCTION
  bool Geo(const int d, const int m, const int k, const int j, const int i,
           ScOvGm &g) const {
    return GeoC<JL>(d, m, k, j, i, g, ScOvNoChart{});
  }
  KOKKOS_INLINE_FUNCTION
  bool GeoAx(const int d, const int m, const int j, const int i, ScOvGm &g) const {
    return GeoP<true, true>(d, m, wb, j, i, g, ScOvNoChart{}, 0.0, 1.0, 0.0);
  }
  // CH: ScOvNoChart (uniform theta, a wedge: today's foot) or ScOvRayC (a stretched theta
  // / the full sphere: the node table, the pole's chart, the global band's phi and the
  // cell window, as sc_sph_sweep_body.inc's), at compile time
  template <bool JL, class CH>
  KOKKOS_INLINE_FUNCTION
  bool GeoC(const int d, const int m, const int k, const int j, const int i,
            ScOvGm &g, const CH &ch) const {
    return GeoP<JL>(d, m, k, j, i, g, ch, tg(m,k-wb,j-wb,2), tg(m,k-wb,j-wb,3),
                    ch.on ? 0.0 : lg.Ph(sz, m, k, wb));
  }
  // the reader at azimuth ph (sin, cos: sp, cp).  AX: a table's (ScOvTb), at azimuth 0
  // whatever its column k, whose foot offsets every column takes
  template <bool JL, bool AX = false, class CH>
  KOKKOS_INLINE_FUNCTION
  bool GeoP(const int d, const int m, const int k, const int j, const int i,
            ScOvGm &g, const CH &ch, const Real sp, const Real cp, const Real ph) const {
    Real nx = dir(d,0), ny = dir(d,1), nz = dir(d,2);
    const Real st = tg(m,k-wb,j-wb,0), ct = tg(m,k-wb,j-wb,1);
    Real mr;
    if constexpr (JL) {
      ScLocCart(dir(d,0), dir(d,1), dir(d,2), st, ct, sp, cp, nx, ny, nz);
      mr = dir(d,0);
      if (inw != jx.In(d)) {return false;}
    } else {
      mr = nx*st*cp + ny*st*sp + nz*ct;
      if (inw != ScInward(mr)) {return false;}
    }
    g.nx = nx;
    g.ny = ny;
    g.nz = nz;
    const Real r = x1v(m,i);
    g.mr = mr;
    g.zr = r*fabs(mr);
    g.p2 = fmax(r*r - g.zr*g.zr, 0.0);
    ScRayChord(inw, 1, 0, m, i, g.zr, g.p2, x1v, x1f, true, g.typ, g.iu, g.ds, g.dso);
    const Real xu = r*st*cp - g.ds*nx, yu = r*st*sp - g.ds*ny, zu = r*ct - g.ds*nz;
    const Real ru = sqrt(xu*xu + yu*yu + zu*zu);
    Real thu = acos(fmin(fmax(zu/ru, -1.0), 1.0));
    Real wx = xu, wy = yu;
    if constexpr (JL) {   // (ray_jiang_lean_wrap: a chord across the theta wall)
      Real wz = zu, sh = 0.0;
      g.cot = ct/st;
      if (jx.Wrap(r*st*cp, r*st*sp, r*ct, nx, ny, nz, g.ds, wx, wy, wz, sh, &g.cot)) {
        thu = acos(fmin(fmax(wz/sqrt(wx*wx + wy*wy + wz*wz), -1.0), 1.0)) + sh;
      }
    }
    // (a table's one fraction for every column: the foot's offset itself, k + sk = 0, so
    // rounded alike on every block)
    const int sj = lg.Sj(m, wb), sk = AX ? -k : lg.Sk(m, wb);
    if constexpr (CH::on) {
      const Real th = ch.sth ? ch.thn(m,j) : lg.Th(sz, m, j, wb);
      Real dph = atan2(wy, wx) - (AX ? ph : (ch.gph ? ch.phc(m,k) : lg.Ph(sz, m, k, wb)));
      dph -= 2.0*M_PI*floor((dph + M_PI)/(2.0*M_PI));
      ScPoleChart(ch.pol != 0, th, thu, dph);   // (behind the pole: the extended chart)
      const Real fj = ch.sth ? ScThFj(ch.thn, m, j, thu, ch.c2w, sj)
                             : (j + sj) + (thu - th)/lg.Dx2(sz, m);
      const Real fk = (k + sk) + dph/lg.Dx3(sz, m);
      g.j0 = static_cast<int>(floor(fj)) - sj;
      g.k0 = static_cast<int>(floor(fk)) - sk;
      g.uj = fj - floor(fj);
      g.uk = fk - floor(fk);
      // (the general kernel's clamp: the band, on the full sphere the cell's window of
      // shell iu's filled depth; counted, a clamp is FATAL at ScPost)
      // (a table's column k = wb stands for all: every one's stencil inside the band)
      int jlo = 0, jhi = ch.c2w - 2, klo = 0, khi = AX ? (2*wb - 1) : (ch.c3w - 2);
      if (ch.pol) {
        const int wu = ch.wsd((inw || g.typ == 3) ? 0 : 1, g.iu);
        klo = k - wu;
        khi = k + wu - 1;
        jlo = j - wu;
        jhi = j + wu - 1;
      }
      bool clp = false;
      if (g.j0 < jlo) {g.j0 = jlo; g.uj = 0.0; clp = true;}
      if (g.j0 > jhi) {g.j0 = jhi; g.uj = 1.0; clp = true;}
      if (g.k0 < klo) {g.k0 = klo; g.uk = 0.0; clp = true;}
      if (g.k0 > khi) {g.k0 = khi; g.uk = 1.0; clp = true;}
      if (clp) {Kokkos::atomic_add(&ch.cnt(0), 1.0);}
    } else {
    Real dph = atan2(wy, wx) - ph;
    dph -= 2.0*M_PI*floor((dph + M_PI)/(2.0*M_PI));
    const Real fj = (j + sj) + (thu - lg.Th(sz, m, j, wb))/lg.Dx2(sz, m);
    const Real fk = (k + sk) + dph/lg.Dx3(sz, m);
    g.j0 = static_cast<int>(floor(fj)) - sj;
    g.k0 = static_cast<int>(floor(fk)) - sk;
    g.uj = fj - floor(fj);
    g.uk = fk - floor(fk);
    }
    g.ir = 0.0;
    if constexpr (JL) {   // (the chord's int ds/r over ds)
      const Real muf = (nx*xu + ny*yu + nz*zu)/ru;
      g.ir = ScJlx::ChordLr(r, mr, x1v(m,g.iu), muf)/fmax(g.ds, 1.0e-300);
    }
    return true;
  }
};
// a stretched theta / the full sphere (ray_jiang_lean): ScOvRay with the chart of the
// general kernel (vgd_thn, ScPoleChart, vgd_phc, the cell window vgd_wsd, the clamp count)
struct ScOvRayC : ScOvRay {
  static constexpr bool on = true;
  int pol, c2w, c3w;
  bool sth, gph;
  decltype(RadiationVet::vgd_thn) thn;
  decltype(RadiationVet::vgd_phc) phc;
  decltype(RadiationVet::vgd_wsd) wsd;
  decltype(RadiationVet::vray_cnt) cnt;
  template <bool JL>
  KOKKOS_INLINE_FUNCTION
  bool Geo(const int d, const int m, const int k, const int j, const int i,
           ScOvGm &g) const {
    return GeoC<JL>(d, m, k, j, i, g, *this);
  }
  KOKKOS_INLINE_FUNCTION
  bool GeoAx(const int d, const int m, const int j, const int i, ScOvGm &g) const {
    return GeoP<true, true>(d, m, wb, j, i, g, *this, 0.0, 1.0, 0.0);
  }
};

// one reader's solve; spe: the segment rule; edge: rays that need the corner rule go to
// the list El instead (a flag, not two kernels: the same rounding on every layout)
// JL: 0 today's, 2 ray_jiang_lean (the gain at the foot's nearest corner), 6 with its limb
// (ray_jiang_lean_limb / _turn); JL bit 8: a stretched theta / the full sphere (ScOvRayC's chart); 16: the full sphere's
// MixP / At<LB, true> (ScSweepPol's arithmetic, so either kernel gives a reader the same)
// Run<F>: the launch's switches as constants, so that its kernel holds the one case it
// runs (all in one: 465 KB of code, a quarter of its stalls waits for instructions):
// 1 no material edge in the shell and no walk, 2 moving gas (dop), 4 spe = 4 (ray_slope),
// 8 no wall that changes a read (vgd_nowall; ScOvRd::Cell: each corner found once, not
// at every read)
template <int JL>
struct ScOvSolve {
  static constexpr int kJL = JL;
  bool edge, dop;
  int spe, n, nkj, nx2, wb, c2, c3, i, pu, pi, oi;
  DvceArray1D<int> L, El;
  Kokkos::View<int, DevMemSpace> En;
  DvceArray2D<Real> p, o;
  std::conditional_t<(JL & 8) != 0, ScOvRayC, ScOvRay> ray;
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK tdk;
  ScOvK ovk;
  ScOvRd rd;
  decltype(RadiationVet::ScMrTab::c) br;
  bool fsw;   // surface moments: the mixed rows' FootSurf (outward)
  bool wk;    // ray_walk: the path through the own shell (ScSegFinish)
  int wkj = 0;   // (ray_jiang_lean_walk: ScSegFinish's chord walk 2 | 3 | 4 in this shell)
  bool wks = false;   // (ray_jiang_lean_walk_sel: only readers whose cell and foot differ)
  // ray_book_lite (sp): the readers' x1 crossings into the shell ring vgd_bxr (slot bxs),
  // as the body kernel's
  bool blx = false;
  int bxs = 0, nmbt = 1;
  DvceArray4D<Real> bxr;
  DvceArray1D<ScOvTb> tb;   // (ray_jiang_lean: the readers' geometry; shell i's from ti)
  int ti = 0;

  template <int F>
  KOKKOS_INLINE_FUNCTION
  void Run(const int c) const {
    constexpr bool pl = (F & 1) != 0, nwl = (F & 8) != 0;
    const bool edge = !pl && this->edge, dop = (F & 2) != 0 || this->dop;
    const bool wk = !pl && this->wk;
    const int wkj = pl ? 0 : this->wkj, spe = ((F & 4) != 0) ? 4 : this->spe;
    const int t = L(c);
    int d, m, k, j;
    ScShCode(t, n, nkj, nx2, wb, wb, d, m, k, j);
    // the table's foot first: its dependent loads (row, donors, their I) overlap the
    // geometry below (the same sum, bitwise)
    constexpr bool jl = (JL != 0);
    constexpr bool lbt = (JL & 4) != 0;   // (ray_jiang_lean_limb: its own instantiation)
    constexpr bool pot = (JL & 16) != 0;   // (the full sphere: MixP)
    Real fo = jl ? 0.0 : ovk.Foot(t, m, i);
    ScOvGm g;
    Real jCc = 0.0, jsc = 1.0, jsm = 1.0;
    if constexpr (jl) {
      if (ray.inw != ray.jx.In(d)) {return;}
      const ScOvTb &q = tb(ti + (m*nx2 + j - wb)*n + d);
      g.typ = q.typ;
      g.iu = (g.typ == 3) ? i : (ray.inw ? (i + 1) : (i - 1));
      g.j0 = j + q.dj;
      g.k0 = k + q.dk;
      g.uj = q.uj;
      g.uk = q.uk;
      g.ds = q.ds;
      g.dso = q.dso;
      g.ir = q.ir;
      g.cot = q.cot;
      jCc = q.Cc;
      jsc = q.sc;
      jsm = q.sm;
      const Real r = ray.x1v(m,i);
      g.mr = ray.dir(d,0);
      g.zr = r*fabs(g.mr);
      g.p2 = fmax(r*r - g.zr*g.zr, 0.0);
      ray.jx.N(m, k, j, d, g.nx, g.ny, g.nz);
    } else {
      if (!ray.template Geo<false>(d, m, k, j, i, g)) {return;}
    }
    const ScSt4 st{g.k0, g.k0 + 1, g.j0, g.j0 + 1, g.uj, g.uk};
    // (a moving gas: each cell its own Gamma, ScLab; the 4 stencil cells' once)
    auto lnG = [&](const int q) {
      return ScLnGamL(g.nx, g.ny, g.nz, p(q,2), p(q,3), p(q,4), p(q,5));
    };
    Real lg4[4];
    for (int e = 0; dop && e < 4; ++e) {
      lg4[e] = lnG(((g.iu == i) ? pi : pu) + (m*c3 + st.K(e))*c2 + st.J(e));
    }
    auto fC = [&](const int v, const int kk, const int jj, const int s) -> Real {
      const int q = ((s == i) ? pi : pu) + (m*c3 + kk)*c2 + jj;
      if (!dop) {return p(q,v);}
      const int dk = kk - st.k0, dj = jj - st.j0;
      // (selects, not an index: lg4 stays in registers)
      const Real lg = (s == g.iu && dk >= 0 && dk < 2 && dj >= 0 && dj < 2) ?
                      ((dk == 0) ? ((dj == 0) ? lg4[0] : lg4[1])
                                 : ((dj == 0) ? lg4[2] : lg4[3])) : lnG(q);
      return p(q,v) + ((v == 0) ? lg : -4.0*lg);
    };
    const Real rf = ray.x1f(m,i);
    if (edge && !(g.typ == 3 && g.p2 < rf*rf) && ScEdgeShare(st, fC, g.iu) > 0.0) {
      El(Kokkos::atomic_fetch_add(&En(), 1)) = t;
      return;
    }
    const int a = oi + t/n;
    const Real gc = (1.0 - (g.nx*o(a,2) + g.ny*o(a,3) + g.nz*o(a,4)))/o(a,5);
    const Real gs = 1.0/SQR(SQR(gc));
    const Real ch0 = o(a,0)*gc, s0 = o(a,1)*gs;
    if (fsw && !ray.inw && !jl) {fo = ovk.FootSurf(t, m, i, ch0, s0, ray.x1v(m,i-1), g.ds);}
    auto lin = [&](const int v) {
      return exp(st.Interp([&](const int kk, const int jj) {
        return fC(v, kk, jj, g.iu);
      }));
    };
    const Real chu = lin(0), su = lin(1);
    // the corners' I only for the jump's slope (thicker, hotter upwind cell)
    // an active stencil: straight from its slab; its branch is this cell's own far enough
    // from the tangent (sure, as in sc_sph_sweep_body.inc)
    const bool act = (st.k0 >= wb && st.k1 < wb + vi.nx3 && st.j0 >= wb &&
                      st.j1 < wb + nx2);
    int64_t b = 0;
    int c3s = 0;
    auto fI = [&](const int kk, const int jj) {
      return act ? vi.d(b + static_cast<int64_t>(vi.n)*(kk +
                             static_cast<int64_t>(c3s)*jj)) : rd(m, d, kk, jj, g.iu);
    };
    Real ivg = 0.0, mI = 0.0;
    // ray_jiang_lean: the foot at index d (a turned ray: its mirror), bilinear in the
    // upwind shell's cells, each corner's light mixed with its angular neighbours (Jiang's
    // explicit term, ScJlx::At); the jump's corners the same mixed light
    Real jcot = 0.0;
    int c3j = 0;
    const int64_t bj = jl ? vi.Base(m, g.iu, c3j) : 0;
    if (jl) {
      jcot = g.cot;
      {   // (lean_g, rays/sc_jlx_kern.hpp: one gain per reader, its reads at the nearest
          // corner except the own ring's (the psi gain's upwind node, the own index): the
          // stencil's bilinear means, made here once; the light of index d bilinear)
        int kn, jn;
        ScJlxNearBil(st.k0, st.k1, st.j0, st.j1, g.uk, g.uj, kn, jn);
        const bool aq = (kn >= wb && kn < wb + vi.nx3 && jn >= wb && jn < wb + nx2);
        const int64_t b00 = nwl ? rd.Cell(m, st.k0, st.j0, g.iu) : 0;
        const int64_t b01 = nwl ? rd.Cell(m, st.k0, st.j1, g.iu) : 0;
        const int64_t b10 = nwl ? rd.Cell(m, st.k1, st.j0, g.iu) : 0;
        const int64_t b11 = nwl ? rd.Cell(m, st.k1, st.j1, g.iu) : 0;
        auto bc = [&](const int kk, const int jj) -> int64_t {
          return (kk == st.k0) ? ((jj == st.j0) ? b00 : b01) : ((jj == st.j0) ? b10 : b11);
        };
        const int64_t bn = bc(kn, jn);
        auto fqc = [&](const int kk, const int jj, const int q) -> Real {
          if (nwl) {return vi.d(bc(kk, jj) + q);}
          const bool a2 = (kk >= wb && kk < wb + vi.nx3 && jj >= wb && jj < wb + nx2);
          return a2 ? vi.d(bj + q + static_cast<int64_t>(vi.n)*(kk + static_cast<int64_t>(c3j)*jj))
                    : rd(m, q, kk, jj, g.iu);
        };
        const int dr = (g.typ == 3) ? ray.jx.Mir(d) : d;
        const Real ib = st.Interp([&](const int kk, const int jj) -> Real {
          return fqc(kk, jj, dr);
        });
        mI = ib;
        const bool trn = (g.typ == 3);
        const int us = trn ? -1 : ray.jx.rec.up(ScJlxRec::S(jcot), d);
        const Real ipb = (us >= 0) ?
            st.Interp([&](const int kk, const int jj) -> Real {return fqc(kk, jj, us);}) : 0.0;
        auto fqn = [&](const int q) -> Real {
          if (!trn && q == d) {return ib;}
          if (q == us) {return ipb;}
          if (nwl) {return vi.d(bn + q);}
          return aq ? vi.d(bj + q + static_cast<int64_t>(vi.n)*(kn + static_cast<int64_t>(c3j)*jn))
                    : rd(m, q, kn, jn, g.iu);
        };
        fo = ScJlxMixG(jCc, ib, ray.jx.template G<lbt, pot>(d, g.ir, jcot, g.ds, trn, jsc, fqn,
                                                            (g.typ == 1) ? i : -1, m, jCc,
                                                            jsm));
      }
      ivg = fo;
    } else if (chu*(g.ds - g.dso) > ch0*g.dso && su > s0) {
      const int dj = Kokkos::max(st.j1 - j, j - st.j0);
      const int dk = Kokkos::max(st.k1 - k, k - st.k0);
      const bool sure = act && fabs(g.mr) > 1.0e-12 + (1.0 + 1.0e-9)*
                        (fabs(dj*ray.lg.Dx2(ray.sz, m)) + fabs(dk*ray.lg.Dx3(ray.sz, m)));
      const bool in = (ray.inw || g.typ == 3);
      bool ok[4], all = true;
      for (int q = 0; q < 4; ++q) {
        ok[q] = ((sure ? ray.inw : (br(m,st.K(q),st.J(q),d) == 0)) == in);
        all = all && ok[q];
      }
      if (act) {b = vi.Base(m, g.iu, c3s) + d;}
      ivg = ScUpwindI(st, fI, ok, all);
    }
    // (ray_slope: the own cell's step of S toward the next shell, vet_foot_plane)
    const Real d0 = (spe == 4 && g.typ == 1) ? s0*o(a,ray.inw ? 6 : 7) : 0.0;
    // (no corner rule here: vim = 0)
    // (vim 0: ScSegFinish reads no corner light, only fo and ivg; today's fI keeps the
    // mixed reads' code out of it)
    // (ray_jiang_lean_walk_sel: the walk only where the reader's own chi or S differs from
    // a foot corner's by more than the corner rule's ratio, kVetCornerRatio)
    constexpr bool wko = jl;
    int wkr = (wko && wkj) ? wkj : (wk ? 1 : 0);
    if (wko && wkj && wks) {
      const Real l0 = fC(0, k, j, i), l1 = fC(1, k, j, i);
      Real dm = 0.0;
      for (int e = 0; e < 4; ++e) {
        dm = fmax(dm, fmax(fabs(fC(0, st.K(e), st.J(e), g.iu) - l0),
                           fabs(fC(1, st.K(e), st.J(e), g.iu) - l1)));
      }
      if (!(dm > log(kVetCornerRatio))) {wkr = wk ? 1 : 0;}
    }
    const bool bx1 = jl && blx && g.typ == 1;
    Real fcx = -1.0e301;
    const Real iv = jl ? ScSegFinish(st, fI, fI, fC, nullptr, g.iu, k, j, i,
                                     fo, ivg, chu, su, ch0, s0, g.ds, g.dso,
                                     true, spe, g.typ, 1, 0, g.p2, rf, g.zr, 0, g.iu, i,
                                     bx1 ? &fcx : nullptr, wkr, d0)
                       : ScSegFinish(st, fI, fI, fC, nullptr, g.iu, k, j, i,
                                     fo, ivg, chu, su, ch0, s0, g.ds, g.dso,
                                     true, spe, g.typ, 1, 0, g.p2, rf, g.zr, 0, g.iu, i,
                                     nullptr, wk, d0);
    const Real ivs = tdk.Step(iv, ch0, g.ds, s0, m, d, k, j, i);
    vi(m,d,k,j,i) = ivs;
    if (bx1 && fcx > -1.0e300) {
      // (the face's light in its own frame, the body kernel's: the face -> reader share
      // of the foot's angular mix taken off)
      const Real bxf = ScPos(fcx) - (g.dso/fmax(g.ds, 1.0e-300))*exp(-chu*(g.ds - g.dso))*
                                    (ivg - mI);
      const Real rat = (iv > 0.0) ? ivs/iv : 0.0;
      // (the upwind centre's light at the reader's own (k, j), an interior band cell: its
      // slab entry straight, rd's read there (no wall, no axis turn), bj as fqc's)
      const Real icu = vi.d(bj + d + static_cast<int64_t>(vi.n)*(k +
                                                              static_cast<int64_t>(c3j)*j));
      bxr(bxs*nmbt + m,d,k-wb,j-wb) = ((iv > 0.0) ? bxf*rat : 0.0) - icu;
    }
  }
};

// vet_foot_shell's functor: S = ScOvSolve<JL> with the switches F
template <class S, int F>
struct ScOvRun {
  S s;
  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {s.template Run<F>(c);}
};

ScOvRay OvRay(RadiationVet *pr, MeshBlockPack *pp, const bool inw) {
  ScJlx jx = ScJlxMake(pr, pp->pmesh->mesh_size.x2min, pp->pmesh->mesh_size.x2max);
  return {inw, pr->vgd_w, pp->pcoord->x1v, pp->pcoord->xx1f, pr->vgd_dir, pr->vgd_trig,
          pp->pmb->mb_size, pr->vgd_lg, jx};
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScOvGeo
//! \brief per sweep: the shells with a material edge; once: sizes, and that the band
//! holds every ray's stencil in every plain shell

void RadiationVet::ScOvGeo() {
  ScOvRays &T = vgd_ov->ry;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w;
  const int nkj = nx2*nx3, c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  const int nmb = pmy_pack->nmb_thispack, is = indcs.is, n1 = indcs.nx1;
  const int x1g = (vgd_nb1 > 1) ? 1 : 0;   // (several levels: also the x1 ghost shells)
  ScPlanesNew();
  T.heldt[0] = T.heldt[1] = -1;
  auto cs_ = vgd_cs;
  const bool dop = ScDop();
  // (several levels: the band is filled to the swept levels' deepest read only, as
  // ScBuild's; deeper band cells, and an unswept level's, are not filled and must not
  // raise the flag: bsg's layers flagged every block-shell, RJWD1) -- the one rule of
  // every geometry, rays/sc_edge.hpp
  const int ws = ScBandFillDepth(wb, vgd_nb1, vgd_wlv, vgd_lcl, indcs.nx1,
                                 vgd_thmir || vgd_thvac);
  // (a stencil with max/min chi > kVetCornerRatio)
  DvceArray2D<int> ed("vet_foot_edge", nmb, n1 + 2*indcs.ng);
  ScEdgeScan(vgd_cur, cs_, dop, nmb, wb, ws, nx2, nx3, is - x1g, indcs.ie + x1g, ed,
             ScEdgeAll{}, vgd_jlx && (vgd_jlx_mu & 1024));
  if (!T.made) {RV_REALLOC(T.edge, nmb, n1 + 2*indcs.ng);}
  Kokkos::deep_copy(vgd_cur, T.edge, ed);
  vgd_cur.fence();
  // the walk's per-shell flag over the level's blocks on every rank (one small vote per
  // sweep): with the rank's blocks alone, whether a smooth reader walked depended on which
  // blocks shared its rank
  T.gedge = ScEdgeLevels(T.edge, nmb, vgd_x1lv, vgd_nb1, n1 + 2*indcs.ng);
  if (T.made) {return;}
  T.made = true;
  for (int lv = 0; lv < vgd_nb1; ++lv) {
    for (int p = 0; p < 2; ++p) {
      const int l0 = std::max(cln_rcut_lo - lv*n1, 0);   // (ScHeadCut)
      const int ia = is + l0 + ((p == 1 && (lv == 0 || l0 > 0)) ? 1 : 0);
      const int ib = indcs.ie - ((p == 0 && lv == vgd_nb1 - 1) ? 1 : 0);
      auto L_ = vgd_shl[p];
      const ScOvRay ray = OvRay(this, pmy_pack, p == 0);
      int nclp = 0;
      Kokkos::parallel_reduce("vet_foot_geo", Kokkos::RangePolicy<>(DevExeSpace(),
                              vgd_shlv[p][lv], vgd_shlv[p][lv+1]),
      KOKKOS_LAMBDA(const int c, int &clp) {
        int d, m, k, j;
        ScShCode(L_(c), n, nkj, nx2, wb, wb, d, m, k, j);
        ScOvGm g;
        for (int s = ia; s <= ib; ++s) {
          // (against the band's FILLED depth ws, ScBandFillDepth: several x1 levels fill
          // only the swept levels' deepest read; a foot past it would read stale cells)
          clp += ray(d, m, k, j, s, g) && (g.j0 < wb - ws || g.j0 > wb + nx2 + ws - 2 ||
                                           g.k0 < wb - ws || g.k0 > wb + nx3 + ws - 2);
        }
      }, nclp);
      // (a stretched theta / the full sphere: ScOvRayC's chart clamps and counts instead)
      if (nclp > 0 && !vgd_sth) {
        ScFatal("ray_foot = overlap: an upwind point beyond the band's filled depth");
      }
    }
  }
  if (vgd_jlx) {
    RV_REALLOC(T.t, 2*T.kPl*nmb*nx2*n);
    auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
    T.hin = (n % 2 == 0) ? ((dh(0,0) < 0.0) ? 0 : n/2) : -1;
    for (int d = 0; d < n && T.hin >= 0; ++d) {
      if ((dh(d,0) < 0.0) != (d >= T.hin && d < T.hin + n/2)) {T.hin = -1;}
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScPlanesNew
//! \brief a new sweep: no shell's data held (ScPlanes); once: sizes, the blocks by level

void RadiationVet::ScPlanesNew() {
  if (vgd_pl == nullptr) {
    vgd_pl = new ScShPlanes;
    ScShPlanes &T = *vgd_pl;
    auto &indcs = pmy_pack->pmesh->mb_indcs;
    const int nmb = pmy_pack->nmb_thispack, wb = vgd_w;
    const int nkj = indcs.nx2*indcs.nx3, ncs = vgd_cs.extent_int(1);
    std::vector<int> mb;
    for (int lv = 0; lv < vgd_nb1; ++lv) {
      T.mbl.push_back(static_cast<int>(mb.size()));
      for (int m = 0; m < nmb; ++m) {
        if (vgd_x1lv[m] == lv) {mb.push_back(m);}
      }
    }
    T.mbl.push_back(nmb);
    RV_REALLOC(T.mb, nmb);
    auto mh = Kokkos::create_mirror_view(T.mb);
    for (int m = 0; m < nmb; ++m) {mh(m) = mb[m];}
    Kokkos::deep_copy(T.mb, mh);
    // (with the beta slots: + each cell's ln ScBetaS)
    RV_REALLOC(T.p, 2*T.kPl*nmb*(indcs.nx3 + 2*wb)*(indcs.nx2 + 2*wb),
               ncs + ((ncs >= 5) ? 1 : 0));
    RV_REALLOC(T.o, 2*T.kPl*nmb*nkj, cln_rslope ? 8 : 6);   // (6, 7: ray_slope)
  }
  vgd_pl->held[0] = vgd_pl->held[1] = -1;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScPlanes
//! \brief the level's shells i and iu (the next one upwind) in vgd_pl: made kPl shells at
//! a time from vgd_cs on ex, before the shell kernel that reads them

void RadiationVet::ScPlanes(const DevExeSpace &ex, const int lv, const int i,
                            const int iu) {
  ScShPlanes &T = *vgd_pl;
  constexpr int kPl = ScShPlanes::kPl;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, wb = vgd_w;
  const int nkj = nx2*nx3, c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  const int nmb = pmy_pack->nmb_thispack;
  const int np = nmb*c3*c2, no = nmb*nkj, x1g = (vgd_nb1 > 1) ? 1 : 0;
  const int m0 = T.mbl[lv], m1 = T.mbl[lv+1], is = indcs.is, ie = indcs.ie;
  if (m1 == m0) {return;}
  for (const int s : {iu, i}) {
    const int h = s/kPl, key = lv*(ie + kPl) + h;
    if (T.held[h % 2] == key) {continue;}
    const int bko = indcs.ks - wb, bjo = indcs.js - wb;   // (band -> mesh index)
    // (none: the top shell's upwind one where no block is above)
    const int qa = std::max(h*kPl, is - x1g), qb = std::min(h*kPl + kPl - 1, ie + x1g);
    if (qb < qa) {continue;}
    T.held[h % 2] = key;
    auto cs_ = vgd_cs;
    auto bv_ = vray_bf;
    const bool dop = ScDop();
    auto p_ = T.p;
    auto o_ = T.o;
    auto mb_ = T.mb;
    const bool sl = cln_rslope;
    auto xf_ = vgd_x1f;
    auto cx1f = pmy_pack->pcoord->xx1f;
    par_for("vet_foot_plane", ex, m0, m1 - 1, 0, c3 - 1, 0, c2 - 1, qa, qb,
    KOKKOS_LAMBDA(const int b, const int k, const int j, const int q) {
      const int m = mb_(b), c = (q % (2*kPl))*np + (m*c3 + k)*c2 + j;
      p_(c,0) = cs_(m,0,k,j,q);
      p_(c,1) = cs_(m,1,k,j,q);
      for (int v = 2; dop && v < 5; ++v) {p_(c,v) = cs_(m,v,k,j,q);}
      if (dop) {p_(c,5) = log(ScBetaS(p_(c,2), p_(c,3), p_(c,4)));}
      if (k < wb || k >= wb + nx3 || j < wb || j >= wb + nx2) {return;}
      if (q < is || q > ie) {return;}
      const int a = (q % (2*kPl))*no + (m*nx3 + k - wb)*nx2 + j - wb;
      o_(a,0) = exp(p_(c,0));
      o_(a,1) = exp(p_(c,1));
      Real b2 = 0.0;
      for (int v = 0; v < 3; ++v) {
        o_(a,2+v) = dop ? bv_(m,v,k+bko,j+bjo,q) : 0.0;
        b2 += SQR(o_(a,2+v));
      }
      o_(a,5) = sqrt(1.0 - b2);
      for (int s = 0; sl && s < 2; ++s) {   // (toward the shell below, above)
        o_(a,6+s) = ScOwnD0(cs_, cx1f, xf_(m), 1, m, k, j, q, q - 1 + 2*s, is, ie, 1.0);
      }
    });
  }
}

// shells qa .. qb of the readers' table (ScOvTb) for one pass and x1 level: every
// (block, row, direction) of the pass; ray: ScOvRay or, with a chart, ScOvRayC; POT: MixP
template <bool POT, class R>
void ScOvGeom(const R &ray, const ScOvRays &T, const DvceArray1D<int> &mb_,
              const DevExeSpace &ex, const int m0,
              const int m1, const int nx2, const int n, const int nb, const int qa,
              const int qb) {
  constexpr int kPl = ScOvRays::kPl;
  auto t_ = T.t;
  const int wb = ray.wb;
  par_for("vet_foot_geom", ex, qa, qb, m0, m1 - 1, 0, nx2 - 1, 0, n - 1,
  KOKKOS_LAMBDA(const int q, const int b, const int jj, const int d) {
    const int m = mb_(b);
    ScOvGm g;
    if (!ray.GeoAx(d, m, jj + wb, q, g)) {return;}
    ScOvTb t;
    t.uj = g.uj;
    t.uk = g.uk;
    t.ds = g.ds;
    t.dso = g.dso;
    t.ir = g.ir;
    t.cot = g.cot;
    t.dj = static_cast<int16_t>(g.j0 - (jj + wb));
    t.dk = static_cast<int16_t>(g.k0 - wb);
    t.typ = static_cast<int16_t>(g.typ);
    t.pad = 0;
    t.Cc = 0.0;
    t.sc = t.sm = 1.0;
    const int im = (g.typ == 1) ? q : -1;
    if constexpr (POT) {
      ray.jx.MixP(d, g.ir, g.cot, g.ds, g.typ == 3, t.Cc, t.sc, t.sm, im, m);
    } else {
      ray.jx.Mix(d, g.ir, g.cot, g.ds, g.typ == 3, t.Cc, t.sc, im, m);
    }
    t_(((q % (2*kPl))*nb + m)*nx2*n + jj*n + d) = t;
  });
}

// vet_foot_shell's launch (today's bounds)
// (its name in a kernel timer: _e where the shell's readers test the corner rule or walk)
template <class S>
void ScOvLaunch(const S &s, const DevExeSpace &ex, const int c0, const int c1) {
  const char *nm = (s.s.edge || s.s.wk || s.s.wkj != 0) ? "vet_foot_shell_e"
                                                        : "vet_foot_shell";
#if defined(KOKKOS_ENABLE_CUDA) && !defined(ATHENA_LB_SCOV) && \
    defined(KOKKOS_ARCH_HOPPER90)
#define ATHENA_LB_SCOV 6   // (H200 c261: -3.7 % s/cycle, bitwise; other archs unmeasured)
#endif
#if defined(KOKKOS_ENABLE_CUDA) && defined(ATHENA_LB_SCOV)
  // (build-time register cap, blocks of 128: 4 = 128, 5 = 102, 6 = 85 registers; the
  // same arithmetic, only occupancy and spills change: bitwise)
  Kokkos::parallel_for(nm, Kokkos::Experimental::require(
      Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<128, ATHENA_LB_SCOV>>(
          ex, c0, c1), Kokkos::Experimental::WorkItemProperty::HintLightWeight), s);
#else
  Kokkos::parallel_for(nm, ScShellPol(ex, c0, c1), s);
#endif
}


//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::ScOvSweep
//! \brief the swept level's readers of plain shell i; true: some may wait in vgd_edl
//! (general kernel), about ScOvRays::ned

bool RadiationVet::ScOvSweep(const bool inw, const int i, const int spe, const int l) {
  ScOvRays &T = vgd_ov->ry;
  constexpr int kPl = ScOvRays::kPl;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w, lv = vgd_hlv;
  const int nkj = nx2*nx3, c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  const int nmb = pmy_pack->nmb_thispack, iu = inw ? (i + 1) : (i - 1), pp = inw ? 0 : 1;
  const ScShPlanes &P = *vgd_pl;
  const int np = nmb*c3*c2, no = nmb*nkj;
  const int m0 = P.mbl[lv], m1 = P.mbl[lv+1], is = indcs.is, ie = indcs.ie;
  if (m1 == m0) {return false;}
  ScPlanes(vgd_cur, lv, i, iu);
  int64_t neq = 0;   // (edge quads: each the foot of about one reader per direction)
  for (int m = 0; m < nmb; ++m) {
    if (vgd_x1lv[m] == lv) {neq += T.edge(m,iu) + T.edge(m,i);}
  }
  const bool edge = (neq > 0);
  T.ned = static_cast<int>(std::min<int64_t>(neq*(n/2), INT_MAX));
  if (edge) {
    if (vgd_edl.extent_int(0) < vgd_shn[pp]) {RV_REALLOC(vgd_edl, vgd_shn[pp]);}
    if (!vgd_edn.is_allocated()) {
      vgd_edn = Kokkos::View<int, DevMemSpace>("vet_vgd_edn");
    }
    Kokkos::deep_copy(vgd_cur, vgd_edn, 0);
  }
  const ScOvSolve<0> s{edge, ScDop(), spe, n, nkj, nx2, wb, c2, c3, i,
                    (iu % (2*kPl))*np, (i % (2*kPl))*np, (i % (2*kPl))*no, vgd_shl[pp],
                    vgd_edl, vgd_edn, P.p, P.o, OvRay(this, pmy_pack, inw), vgd_i, ScTd(),
                    vgd_ov->Get(pp), ScOvReader(), vgd_mrt.c, vgd_ov->sw, cln_walk};
  const int c0 = vgd_shlv[pp][lv], c1 = vgd_shlv[pp][lv+1];
  // ray_jiang_lean_walk: the chord walk only in shells whose stencils hold a material edge
  // (the corner rule's flag of shells iu, i): there the line's segment misses a clump's
  // chi and S; elsewhere today's segment (RJW1 m35: no s/step cost; walking every shell
  // +75 %)
  const int ns = indcs.nx1 + 2*indcs.ng;
  const bool gedge = (T.gedge[static_cast<size_t>(lv)*ns + iu] != 0 ||
                      T.gedge[static_cast<size_t>(lv)*ns + i] != 0);
  const int wkj = gedge ? ((vgd_jlx_mu >> 5) & 7) : 0;
  // ray_book_lite (sp): the plain shells' readers book their x1 crossing as the body's
  const bool blx = vgd_blite && vgd_jlx && vgd_bx_open;
  // (the readers' table of shell i's batch: plain shells, the pass's only)
  auto geom = [&](const auto &ray, auto pot) {
    const int h = i/kPl, key = 2*(lv*(ie + kPl) + h) + pp;
    if (T.heldt[h % 2] == key) {return;}
    T.heldt[h % 2] = key;
    // (swept shells only: below the cut a chord may leave the band, a counted clamp)
    const int lc = (vgd_nb1 > 1) ? vgd_lcl[lv] : vgd_scut;
    const bool lo = (lv == 0 || vgd_lcl[lv - 1] >= indcs.nx1);   // (none swept below)
    const int ia = is + lc + ((!inw && lo) ? 1 : 0);
    const int ib = ie - ((inw && lv == vgd_nb1 - 1) ? 1 : 0);
    ScOvGeom<decltype(pot)::value>(ray, T, P.mb, vgd_cur, m0, m1, nx2, n, nmb,
                                   std::max(h*kPl, ia), std::min(h*kPl + kPl - 1, ib));
  };
  auto go = [&](auto sv) {
    sv.tb = T.t;
    sv.ti = (i % (2*kPl))*nmb*nx2*n;
    sv.blx = blx;
    sv.bxs = (l >= 0) ? (l & 1) : 0;
    sv.nmbt = nmb;
    sv.bxr = vgd_bxr;
    sv.wkj = wkj;
    sv.wks = (vgd_jlx_mu & 512) != 0;
    using S = decltype(sv);
    if constexpr (S::kJL != 0) {
      if (sv.dop && sv.spe == 4) {
        const bool pl = !sv.edge && !sv.wk && sv.wkj == 0;
        if (vgd_nowall && !sv.rd.ws.on && (vgd_raw || nx3 > 1)) {
          if (pl) {
            ScOvLaunch(ScOvRun<S, 15>{sv}, vgd_cur, c0, c1);
          } else {
            ScOvLaunch(ScOvRun<S, 14>{sv}, vgd_cur, c0, c1);
          }
        } else if (pl) {
          ScOvLaunch(ScOvRun<S, 7>{sv}, vgd_cur, c0, c1);
        } else {
          ScOvLaunch(ScOvRun<S, 6>{sv}, vgd_cur, c0, c1);
        }
        return;
      }
    }
    ScOvLaunch(ScOvRun<S, 0>{sv}, vgd_cur, c0, c1);
  };
  // a stretched theta / the full sphere:
  // ScOvRayC's chart, the full sphere also MixP (bit 16)
  if (vgd_jlx && vgd_sth) {
    auto &indcs2 = pmy_pack->pmesh->mb_indcs;
    const ScOvRayC rc{s.ray, vgd_pol ? 2 : 0, indcs2.nx2 + 2*wb, indcs2.nx3 + 2*wb,
                      vgd_sth, vgd_gband, vgd_thn, vgd_phc, vgd_wsd, vray_cnt};
    auto goc = [&](auto tag) {
      constexpr int J = decltype(tag)::value;
      go(ScOvSolve<J>{s.edge, s.dop, s.spe, s.n, s.nkj, s.nx2, s.wb, s.c2, s.c3, s.i,
                      s.pu, s.pi, s.oi, s.L, s.El, s.En, s.p, s.o, rc, s.vi, s.tdk, s.ovk,
                      s.rd, s.br, s.fsw, s.wk});
    };
    const bool lk = (vgd_jlx_mu & 24) != 0;
    if (vgd_pol) {geom(rc, std::true_type{});} else {geom(rc, std::false_type{});}
    if (vgd_pol) {
      if (lk) {goc(std::integral_constant<int, 30>{});} else {goc(std::integral_constant<int, 26>{});}
    } else {
      if (lk) {goc(std::integral_constant<int, 14>{});} else {goc(std::integral_constant<int, 10>{});}
    }
    return edge;
  }
  if (vgd_jlx) {geom(s.ray, std::false_type{});}
  if (vgd_jlx && (vgd_jlx_mu & 24)) {go(ScOvSolve<6>{s.edge,
      s.dop, s.spe, s.n, s.nkj, s.nx2, s.wb, s.c2, s.c3, s.i, s.pu, s.pi, s.oi, s.L, s.El,
      s.En, s.p, s.o, s.ray, s.vi, s.tdk, s.ovk, s.rd, s.br, s.fsw, s.wk});
  } else if (vgd_jlx) {go(ScOvSolve<2>{s.edge, s.dop, s.spe, s.n,
      s.nkj, s.nx2, s.wb, s.c2, s.c3, s.i, s.pu, s.pi, s.oi, s.L, s.El, s.En, s.p, s.o,
      s.ray, s.vi, s.tdk, s.ovk, s.rd, s.br, s.fsw, s.wk});
  } else {go(s);}
  return edge;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBookLat
//! \brief ray_book_lat (sp, ray_jiang_lean, ray_book_lite): shell i of pass inw (x1 level
//! lv), after its readers.  The Cartesian slab's books (ScSlabFaceSum) on the sphere: per
//! column (k, j) and direction d of the pass, over the readers whose lines (ScLineWalk,
//! the line ScSegFinish's walk sums; offsets linear from the foot to the centre) cross
//! this column's low x2 / x3 faces in shells iu and i or its x1 face, (1) the foot's
//! donor-cell shift in shell iu (the bilinear foot is the donor-cell remap: the reader's
//! light crosses the faces between its column and its foot's cells), (2) each crossing's
//! light less the foot's (shell iu) or the light (shell i), (3) the x1 crossing at the
//! line's column into vgd_bxr (BookX1Shell's), the light less the upwind centre's.  Each
//! line carries its tube's energy w |mu| A_1 (A_1: the x1 face of its reader's column),
//! per unit area of the face it crosses, so a vacuum cell's lines enter and leave it with
//! the same energy.  The lines' shape is this column's own (its reader's foot offsets):
//! on the sphere a neighbour's differs by O(its gradient).  Each book is the line's light less
//! the face's upwind light, which RayFaceSums' lat sums still (a uniform field: no book);
//! a reader without a foot in shell iu (the first / top shell, a turned ray) books none.
//! Into cln_fadd slots 4 - 7 (x2), 8 - 11 (x3), per unit area in the
//! face basis (ray_jiang_lean: dir_'s local components), added over the sweep

void RadiationVet::ScBookLat(const bool inw, const int i, const int l, const int lv) {
  if (!(vgd_bkl && vgd_blite && vgd_jlx && vgd_bx_open) || cln_fadd.extent_int(1) < 12) {
    return;
  }
  if (vgd_locf != 1) {ScFatal("ray_book_lat: sp with ray_jiang_lean only");}
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, wb = vgd_w;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, ks = indcs.ks, js = indcs.js;
  const int is = indcs.is, ie = indcs.ie, ib = l & 1;
  const int nk = nx3 + 2*wb, nj = nx2 + 2*wb;
  const bool thr = (nx3 > 1);
  const ScOvRay ray = OvRay(this, pmy_pack, inw);
  // (a stretched theta / the full sphere: the foot on ScOvRayC's chart, as ScOvSweep's)
  const bool chs = vgd_sth;
  const ScOvRayC rc{ray, vgd_pol ? 2 : 0, nx2 + 2*wb, nx3 + 2*wb, vgd_sth, vgd_gband,
                    vgd_thn, vgd_phc, vgd_wsd, vray_cnt};
  const int n1 = indcs.nx1;
  auto lcv_ = vgd_lcv;   // (each block's first swept shell, ScCutSet)
  const ScOvRd rd = ScOvReader();
  auto cs_ = vgd_cs;
  const bool dop_ = ScDop();
  auto dir_ = vgd_dir;
  auto fa = cln_fadd;
  auto bxr = vgd_bxr;
  auto x1f_ = vgd_x1f;
  const SolveArgs *px = vgd_bxpx;
  auto x3f = pmy_pack->pcoord->xx3f;
  auto x3v = pmy_pack->pcoord->x3v;
  // (several MeshBlocks along x1: shell iu of a block's edge shell is the x1 ghost, which
  // the sweep reads (ScSweepX1); its faces are the next block's: not booked here, their
  // upwind sums stand)
  const bool ghu = (!inw && i == is) || (inw && i == ie);
  const int iu = inw ? (i + 1) : (i - 1), ifa = inw ? (i + 1) : i;
  const int e3 = cln_s.extent_int(2), e2 = cln_s.extent_int(3);
  par_for("vet_book_lat", vgd_cur, 0, nmb - 1, ks, indcs.ke, js, indcs.je,
  KOKKOS_LAMBDA(const int m, const int kc, const int jc) {
    if ((x1f_(m) >> 3) != lv) {return;}
    // (the sweep's own segments: the top face's inflow, the first swept shell's inner face
    // (typ 2): no foot in shell iu, the upwind sums alone)
    const int lcb = lcv_(m);
    if (inw ? (l == n1 - 1 && (x1f_(m) & 2)) : (l == lcb)) {return;}
    const bool edg = ghu;   // (shell iu's faces not this block's)
    const SolveArgs &x = *px;
    const int k = kc - ks + wb, j = jc - js + wb;   // (band index space)
    // a face area of band column (kb, jb) in shell s (mesh index, held in the ghosts)
    auto am = [&](const int dir, const int kb, const int jb, const int s) -> Real {
      int kk = kb - wb + ks, jj = jb - wb + js;
      kk = (kk < 0) ? 0 : ((kk >= e3) ? e3 - 1 : kk);
      jj = (jj < 0) ? 0 : ((jj >= e2) ? e2 - 1 : jj);
      return x.area[dir](m,kk,jj,s);
    };
    auto inb = [&](const int kk, const int jj) {
      return kk >= 0 && kk < nk && jj >= 0 && jj < nj;
    };
    Real qa[2][2][4] = {};   // (shell iu, i; x2, x3; E and 3 momentum)
    // the low x2 / x3 faces' vectors in their bases (RayFaceSums' face, turned), shells
    // iu, i: each book is a line's light less the face's upwind light, which RayFaceSums'
    // lat sums (an isotropic field: no book, its exact zero kept)
    Real fv[2][2][3] = {};
    for (int sh = 0; sh < 2; ++sh) {
      for (int ax = 0; ax < (thr ? 2 : 1); ++ax) {
        Real v[3], e[3][3];
        FaceVector(x, x3f, 1 + ax, m, kc, jc, sh ? i : iu, v);
        LocalBasis((ax == 0) ? x.x2f(m,jc) : x.x2v(m,jc), (ax == 0) ? x3v(m,kc) : x3f(m,kc), e);
        for (int r = 0; r < 3; ++r) {
          fv[sh][ax][r] = e[r][0]*v[0] + e[r][1]*v[1] + e[r][2]*v[2];
        }
      }
    }
    for (int d = 0; d < n; ++d) {
      ScOvGm g;
      if (!(chs ? ray.template GeoC<true>(d, m, k, j, i, g, rc)
                : ray.template GeoC<true>(d, m, k, j, i, g, ScOvNoChart{}))) {
        continue;   // (the other pass)
      }
      const Real wd = dir_(d,3), amu = fabs(g.mr);
      auto book = [&](const int sh, const int ax, const Real v) {
        qa[sh][ax][0] += v;
        for (int c = 0; c < 3; ++c) {qa[sh][ax][1+c] += v*dir_(d,c);}
      };
      // (the face's upwind light, as lat: the lower cell's where n . a > 0)
      auto iup = [&](const int sh, const int ax) -> Real {
        const Real f = dir_(d,0)*fv[sh][ax][0] + dir_(d,1)*fv[sh][ax][1] +
                       dir_(d,2)*fv[sh][ax][2];
        const int s = sh ? i : iu;
        return (f > 0.0) ? rd(m, d, k - ax, j - (1 - ax), s) : rd(m, d, k, j, s);
      };
      if (g.typ != 1) {continue;}   // (a turned ray: no foot in shell iu, the upwind sums)
      const Real ds = g.ds, sf = ds - fmin(g.dso, ds);
      const int jb = g.j0 - j, kb = thr ? (g.k0 - k) : 0;
      const Real ugj = g.uj, ugk = thr ? g.uk : 0.0;
      const Real fjw = Real(jb) + ugj, fkw = thr ? (Real(kb) + ugk) : 0.0;
      const Real t0 = wd*amu*am(0, k, j, ifa);   // (this column's tube)
      // (1) the foot's donor-cell shift across this column's low faces in shell iu (the
      // slab's g12: the x3 (x2) part halved, the two shifts commute)
      {
        bool ok = true;
        auto ipq = [&](const int dk, const int dj) -> Real {
          if (!inb(k + dk, j + dj)) {ok = false; return 0.0;}
          return rd(m, d, k + dk, j + dj, iu);
        };
        const Real a2 = ugj, a3 = ugk;
        const int o2 = jb, o3 = kb;
        auto g2f = [&](const int q) {
          return thr ? 0.5*(ipq(0,q) + (1.0 - a3)*ipq(o3,q) + a3*ipq(o3+1,q)) : ipq(0,q);
        };
        auto g3f = [&](const int q) {
          return 0.5*(ipq(q,0) + (1.0 - a2)*ipq(q,o2) + a2*ipq(q,o2+1));
        };
        Real gg[2] = {0.0, 0.0};
        for (int c = 0; c < (thr ? 2 : 1); ++c) {
          const Real sh = (c == 0) ? fjw : fkw, s = fabs(sh), fl = floor(s);
          const int nn = static_cast<int>(fl), sg = (sh < 0.0) ? 1 : -1;
          auto gq = [&](const int q) {return (c == 0) ? g2f(q) : g3f(q);};
          Real p = (s - fl)*gq((sg > 0) ? (-1 - nn) : nn);
          for (int q = 0; q < nn; ++q) {p += gq((sg > 0) ? (-1 - q) : q);}
          const Real ar = am(1 + c, k, j, iu);
          gg[c] = (ar > 0.0) ? t0*sg*(p - s*iup(0, c))/ar : 0.0;
        }
        if (ok) {
          book(0, 0, gg[0]);
          if (thr) {book(0, 1, gg[1]);}
        }
      }
      // (2) + (3): the readers' lines that cross this column's faces
      auto foot = [&](const int kr, const int jr, Real &iv) -> bool {
        const int j0r = jr + jb, k0r = kr + kb, k1r = thr ? 1 : 0;
        if (!inb(kr, jr) || !inb(k0r, j0r) || !inb(k0r + k1r, j0r + 1)) {return false;}
        auto lp = [](const Real a, const Real b, const Real u) {return a + u*(b - a);};
        iv = lp(lp(rd(m, d, k0r, j0r, iu), rd(m, d, k0r, j0r + 1, iu), ugj),
                lp(rd(m, d, k0r + k1r, j0r, iu), rd(m, d, k0r + k1r, j0r + 1, iu), ugj),
                ugk);
        return iv >= 0.0;
      };
      Real gx = 0.0, sv;
      const Real iu0 = rd(m, d, k, j, iu);   // (the x1 face's upwind light, rflux's)
      const bool self = foot(k, j, sv);
      for (int e = 0; e < 64; ++e) {
        ScLineEv ev;
        if (!ScLineWalk(fjw, fkw, ds, sf, false, 0.0, [](int, int, int, bool) {
              return 0.0;}, e, 128, ev)) {break;}
        const int kr = k - ((ev.kind == 3) ? ((ev.k1 > ev.k0) ? ev.k1 : ev.k0) : ev.k0);
        const int jr = j - ((ev.kind == 2) ? ((ev.j1 > ev.j0) ? ev.j1 : ev.j0) : ev.j0);
        Real ivr;
        if (!foot(kr, jr, ivr)) {continue;}
        bool in = true;
        auto fcr = [&](const int c, const int dk, const int dj, const bool own) {
          const int kk = kr + dk, jj = jr + dj;
          if (!inb(kk, jj)) {in = false; return 0.0;}
          return ScLab(cs_, dop_, c, m, kk, jj, own ? i : iu, g.nx, g.ny, g.nz);
        };
        ScLineEv el;
        if (!ScLineWalk(fjw, fkw, ds, sf, true, ivr, fcr, e, 128, el) || !in) {continue;}
        const Real tr = wd*amu*am(0, kr, jr, ifa);   // (the reader's tube)
        if (ev.kind == 1) {
          gx += (t0 > 0.0) ? (tr/t0)*(el.I - iu0) : 0.0;
        } else {
          const int sgn = (ev.kind == 2) ? ((ev.j1 > ev.j0) ? 1 : -1)
                                         : ((ev.k1 > ev.k0) ? 1 : -1);
          const int ax = ev.kind - 2;
          const Real ar = am(1 + ax, k, j, ev.own ? i : iu);
          if (!(ar > 0.0)) {continue;}
          book(ev.own ? 1 : 0, ax, tr*sgn*(el.I - (ev.own ? iup(1, ax) : ivr))/ar);
        }
      }
      if (self) {bxr(ib*nmb + m,d,kc-ks,jc-js) = gx;}
    }
    for (int c = 0; c < 4; ++c) {
      if (!edg) {
        fa(m,4+c,kc,jc,iu) += qa[0][0][c];
        fa(m,8+c,kc,jc,iu) += qa[0][1][c];
      }
      fa(m,4+c,kc,jc,i) += qa[1][0][c];
      fa(m,8+c,kc,jc,i) += qa[1][1][c];
    }
  });
}

}  // namespace radvet
