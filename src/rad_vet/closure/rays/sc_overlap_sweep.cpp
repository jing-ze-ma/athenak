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
#include "rad_vet/closure/rays/sc_jlx.hpp"

namespace radvet {

namespace {
// the geometry of reader (d, m, k, j) in plain shell i, as sc_sph_sweep_body.inc's; false
// for a ray of the other pass.  typ: 1 from shell iu, 3 turned (iu = i)
struct ScOvGm {
  int typ, iu, j0, k0;
  Real mr, ds, dso, zr, p2, uj, uk;
  Real nx, ny, nz, ir;   // (the reader's Cartesian n; ray_jiang_lean: the path factor Lr/ds)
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
  // CH: ScOvNoChart (uniform theta, a wedge: today's foot) or ScOvRayC (a stretched theta
  // / the full sphere: the node table, the pole's chart, the global band's phi and the
  // cell window, as sc_sph_sweep_body.inc's), at compile time
  template <bool JL, class CH>
  KOKKOS_INLINE_FUNCTION
  bool GeoC(const int d, const int m, const int k, const int j, const int i,
            ScOvGm &g, const CH &ch) const {
    Real nx = dir(d,0), ny = dir(d,1), nz = dir(d,2);
    const Real st = tg(m,k-wb,j-wb,0), ct = tg(m,k-wb,j-wb,1);
    const Real sp = tg(m,k-wb,j-wb,2), cp = tg(m,k-wb,j-wb,3);
    Real mr;
    if constexpr (JL) {
      jx.N(m, k, j, d, nx, ny, nz);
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
      if (jx.Wrap(r*st*cp, r*st*sp, r*ct, nx, ny, nz, g.ds, wx, wy, wz, sh)) {
        thu = acos(fmin(fmax(wz/sqrt(wx*wx + wy*wy + wz*wz), -1.0), 1.0)) + sh;
      }
    }
    const int sj = lg.Sj(m, wb), sk = lg.Sk(m, wb);
    if constexpr (CH::on) {
      const Real th = ch.sth ? ch.thn(m,j) : lg.Th(sz, m, j, wb);
      Real dph = atan2(wy, wx) - (ch.gph ? ch.phc(m,k) : lg.Ph(sz, m, k, wb));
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
      int jlo = 0, jhi = ch.c2w - 2, klo = 0, khi = ch.c3w - 2;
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
    Real dph = atan2(wy, wx) - lg.Ph(sz, m, k, wb);
    dph -= 2.0*M_PI*floor((dph + M_PI)/(2.0*M_PI));
    const Real fj = (j + sj) + (thu - lg.Th(sz, m, j, wb))/lg.Dx2(sz, m);
    const Real fk = (k + sk) + dph/lg.Dx3(sz, m);
    g.j0 = static_cast<int>(floor(fj)) - sj;
    g.k0 = static_cast<int>(floor(fk)) - sk;
    g.uj = fj - floor(fj);
    g.uk = fk - floor(fk);
    }
    g.ir = 0.0;
    if constexpr (JL) {   // (the chord's int ds/r over ds, ScJaSolve::FootLr's)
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
};

// one reader's solve; spe: the segment rule; edge: rays that need the corner rule go to
// the list El instead (a flag, not two kernels: the same rounding on every layout)
// JL: 0 today's, 1 ray_jiang_lean with the gain at every corner, 2 at the nearest corner
// JL bit 8: a stretched theta / the full sphere (ScOvRayC's chart); 16: the full sphere's
// MixP / At<LB, true> (ScSweepPol's arithmetic, so either kernel gives a reader the same)
template <int JL>
struct ScOvSolve {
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

  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {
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
    if (!ray.template Geo<(JL != 0)>(d, m, k, j, i, g)) {return;}
    const ScSt4 st{g.k0, g.k0 + 1, g.j0, g.j0 + 1, g.uj, g.uk};
    // (a moving gas: each cell its own Gamma, ScLab; the 4 stencil cells' once)
    auto lnG = [&](const int q) {
      return ScLnGamS(g.nx, g.ny, g.nz, p(q,2), p(q,3), p(q,4), p(q,5));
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
    Real ivg = 0.0;
    // ray_jiang_lean: the foot at index d (a turned ray: its mirror), bilinear in the
    // upwind shell's cells, each corner's light mixed with its angular neighbours (Jiang's
    // explicit term, ScJlx::At); the jump's corners the same mixed light
    Real jCc = 0.0, jsc = 1.0, jcot = 0.0, jsm = 1.0;
    int c3j = 0;
    const int64_t bj = jl ? vi.Base(m, g.iu, c3j) : 0;
    auto fIm = [&](const int kk, const int jj) -> Real {
      const bool aq = (kk >= wb && kk < wb + vi.nx3 && jj >= wb && jj < wb + nx2);
      // (the full sphere's MixP scale jsm only in its instances: the others' code as before)
      if constexpr (pot) {
        return ray.jx.template At<lbt, true>(d, g.ir, jcot, g.ds, g.typ == 3, jCc, jsc, [&](const int q) -> Real {
          return aq ? vi.d(bj + q + static_cast<int64_t>(vi.n)*(kk + static_cast<int64_t>(c3j)*jj))
                    : rd(m, q, kk, jj, g.iu);
        }, (g.typ == 1) ? i : -1, m, jsm);
      } else {
      return ray.jx.template At<lbt>(d, g.ir, jcot, g.ds, g.typ == 3, jCc, jsc, [&](const int q) -> Real {
        return aq ? vi.d(bj + q + static_cast<int64_t>(vi.n)*(kk + static_cast<int64_t>(c3j)*jj))
                  : rd(m, q, kk, jj, g.iu);
      }, (g.typ == 1) ? i : -1, m);
      }
    };
    if (jl) {
      jcot = ray.tg(m,k-wb,j-wb,1)/ray.tg(m,k-wb,j-wb,0);
      if constexpr (pot) {
        ray.jx.MixP(d, g.ir, jcot, g.ds, g.typ == 3, jCc, jsc, jsm, (g.typ == 1) ? i : -1, m);
      } else {
        ray.jx.Mix(d, g.ir, jcot, g.ds, g.typ == 3, jCc, jsc, (g.typ == 1) ? i : -1, m);
      }
      if constexpr ((JL & 3) == 2) {   // (ray_jiang_lean_g: the gain at the nearest corner)
        const int kn = (g.uk < 0.5) ? st.k0 : st.k1, jn = (g.uj < 0.5) ? st.j0 : st.j1;
        const bool aq = (kn >= wb && kn < wb + vi.nx3 && jn >= wb && jn < wb + nx2);
        auto fqn = [&](const int q) -> Real {
          return aq ? vi.d(bj + q + static_cast<int64_t>(vi.n)*(kn + static_cast<int64_t>(c3j)*jn))
                    : rd(m, q, kn, jn, g.iu);
        };
        const int dr = (g.typ == 3) ? ray.jx.Mir(d) : d;
        fo = (1.0 - jCc)*st.Interp([&](const int kk, const int jj) -> Real {
          const bool a2 = (kk >= wb && kk < wb + vi.nx3 && jj >= wb && jj < wb + nx2);
          return a2 ? vi.d(bj + dr + static_cast<int64_t>(vi.n)*(kk + static_cast<int64_t>(c3j)*jj))
                    : rd(m, dr, kk, jj, g.iu);
        }) + ray.jx.template G<lbt, pot>(d, g.ir, jcot, g.ds, g.typ == 3, jsc, fqn, (g.typ == 1) ? i : -1, m,
                      jCc, jsm);   // (jCc: ray_jiang_lean_limb's own-part change, at this corner)
      } else {
        fo = st.Interp(fIm);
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
    // (the walk's code only in the lean_g kernels <2 | 6>: <1 | 5> keep their stack)
    constexpr bool wko = ((JL & 7) == 2 || (JL & 7) == 6);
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
    const Real iv = jl ? ScSegFinish(st, fI, fI, fC, nullptr, g.iu, k, j, i,
                                     fo, ivg, chu, su, ch0, s0, g.ds, g.dso,
                                     true, spe, g.typ, 1, 0, g.p2, rf, g.zr, 0, g.iu, i,
                                     nullptr, wkr, d0)
                       : ScSegFinish(st, fI, fI, fC, nullptr, g.iu, k, j, i,
                                     fo, ivg, chu, su, ch0, s0, g.ds, g.dso,
                                     true, spe, g.typ, 1, 0, g.p2, rf, g.zr, 0, g.iu, i,
                                     nullptr, wk, d0);
    vi(m,d,k,j,i) = tdk.Step(iv, ch0, g.ds, s0, m, d, k, j, i);
  }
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
  T.held[0] = T.held[1] = -1;
  auto cs_ = vgd_cs;
  const bool dop = ScDop();
  // (several levels: the band is filled to the levels' deepest read only, ScSource)
  int ws = wb;
  // (as ScBuild's ScHaloCs: the swept levels' deepest read only; deeper band cells, and an
  // unswept level's, are not filled and must not raise the flag: bsg's layers flagged
  // every block-shell, RJWD1)
  if (x1g == 1 && static_cast<int>(vgd_wlv.size()) == vgd_nb1 && !vgd_thmir && !vgd_thvac) {
    ws = 0;
    for (int lv = 0; lv < vgd_nb1; ++lv) {
      if (vgd_lcl[lv] < indcs.nx1) {ws = std::max(ws, vgd_wlv[lv]);}
    }
    ws = std::max(1, std::min(ws, wb));
  }
  // (a stencil with max/min chi > kVetCornerRatio)
  DvceArray2D<int> ed("vet_foot_edge", nmb, n1 + 2*indcs.ng);
  par_for("vet_foot_edge", vgd_cur, 0, nmb - 1, wb - ws, wb + nx3 + ws - 2, wb - ws,
          wb + nx2 + ws - 2, is - x1g, indcs.ie + x1g,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int q) {
    const Real a = cs_(m,0,k,j,q), b = cs_(m,0,k,j+1,q), c = cs_(m,0,k+1,j,q);
    const Real d = cs_(m,0,k+1,j+1,q);
    // (a moving gas: ScLab's ln Gamma widens the spread by at most 2 atanh|beta|)
    Real bm = 0.0;
    for (int e = 0; dop && e < 4; ++e) {
      const int kk = k + e/2, jj = j + e%2;
      bm = fmax(bm, sqrt(SQR(cs_(m,2,kk,jj,q)) + SQR(cs_(m,3,kk,jj,q)) +
                         SQR(cs_(m,4,kk,jj,q))));
    }
    // (atanh(0) = 0 exactly: skipped without the beta slots; a flag already set is not
    // written again, so the threads of one shell do not fight over its cache line)
    if (!(fmax(fmax(a, b), fmax(c, d)) - fmin(fmin(a, b), fmin(c, d)) <
          (1.0 - 1.0e-9)*log(kVetCornerRatio) - (dop ? 2.0*atanh(bm) : 0.0)) &&
        ed(m,q) == 0) {
      ed(m,q) = 1;
    }
  });
  if (!T.made) {RV_REALLOC(T.edge, nmb, n1 + 2*indcs.ng);}
  Kokkos::deep_copy(vgd_cur, T.edge, ed);
  vgd_cur.fence();
  if (T.made) {return;}
  T.made = true;
  std::vector<int> mb;
  for (int lv = 0; lv < vgd_nb1; ++lv) {
    T.mbl.push_back(static_cast<int>(mb.size()));
    for (int m = 0; m < nmb; ++m) {
      if (vgd_x1lv[m] == lv) {mb.push_back(m);}
    }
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
          clp += ray(d, m, k, j, s, g) && (g.j0 < 0 || g.j0 > c2 - 2 || g.k0 < 0 ||
                                           g.k0 > c3 - 2);
        }
      }, nclp);
      // (a stretched theta / the full sphere: ScOvRayC's chart clamps and counts instead)
      if (nclp > 0 && !vgd_sth) {
        ScFatal("ray_foot = overlap: an upwind point beyond the band");
      }
    }
  }
  T.mbl.push_back(nmb);
  RV_REALLOC(T.mb, nmb);
  auto mh = Kokkos::create_mirror_view(T.mb);
  for (int m = 0; m < nmb; ++m) {mh(m) = mb[m];}
  Kokkos::deep_copy(T.mb, mh);
  // (with the beta slots: + each cell's ScBetaS)
  const int ncs = vgd_cs.extent_int(1);
  RV_REALLOC(T.p, 2*T.kPl*nmb*c3*c2, ncs + ((ncs >= 5) ? 1 : 0));
  RV_REALLOC(T.o, 2*T.kPl*nmb*nkj, cln_rslope ? 8 : 6);   // (7, 8: ray_slope)
}

// vet_foot_shell's launch (today's bounds)
template <class S>
void ScOvLaunch(const S &s, const DevExeSpace &ex, const int c0, const int c1,
                const bool plain = false) {
  // (ray_jiang_lean_lb 0: the lean kernel without today's register cap, its own spills)
  if (plain) {
    Kokkos::parallel_for("vet_foot_shell", ScShellPol(ex, c0, c1), s);
    return;
  }
#if defined(KOKKOS_ENABLE_CUDA) && !defined(ATHENA_LB_SCOV) && \
    defined(KOKKOS_ARCH_HOPPER90)
#define ATHENA_LB_SCOV 6   // (H200 c261: -3.7 % s/cycle, bitwise; other archs unmeasured)
#endif
#if defined(KOKKOS_ENABLE_CUDA) && defined(ATHENA_LB_SCOV)
  // (build-time register cap, blocks of 128: 4 = 128, 5 = 102, 6 = 85 registers; the
  // same arithmetic, only occupancy and spills change: bitwise)
  Kokkos::parallel_for("vet_foot_shell", Kokkos::Experimental::require(
      Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<128, ATHENA_LB_SCOV>>(
          ex, c0, c1), Kokkos::Experimental::WorkItemProperty::HintLightWeight), s);
#else
  Kokkos::parallel_for("vet_foot_shell", ScShellPol(ex, c0, c1), s);
#endif
}


//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::ScOvSweep
//! \brief the swept level's readers of plain shell i; true: some may wait in vgd_edl
//! (general kernel)

bool RadiationVet::ScOvSweep(const bool inw, const int i, const int spe) {
  ScOvRays &T = vgd_ov->ry;
  constexpr int kPl = ScOvRays::kPl;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w, lv = vgd_hlv;
  const int nkj = nx2*nx3, c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  const int nmb = pmy_pack->nmb_thispack, iu = inw ? (i + 1) : (i - 1), pp = inw ? 0 : 1;
  const int np = nmb*c3*c2, no = nmb*nkj, x1g = (vgd_nb1 > 1) ? 1 : 0;
  const int m0 = T.mbl[lv], m1 = T.mbl[lv+1], is = indcs.is, ie = indcs.ie;
  if (m1 == m0) {return false;}
  for (const int s : {iu, i}) {
    const int h = s/kPl, key = lv*(ie + kPl) + h;
    if (T.held[h % 2] == key) {continue;}
    T.held[h % 2] = key;
    const int bko = indcs.ks - wb, bjo = indcs.js - wb;   // (band -> mesh index)
    const int qa = std::max(h*kPl, is - x1g), qb = std::min(h*kPl + kPl - 1, ie + x1g);
    auto cs_ = vgd_cs;
    auto bv_ = vray_bf;
    const bool dop = ScDop();
    auto p_ = T.p;
    auto o_ = T.o;
    auto mb_ = T.mb;
    const bool sl = (spe == 4);
    auto xf_ = vgd_x1f;
    auto cx1f = pmy_pack->pcoord->xx1f;
    par_for("vet_foot_plane", vgd_cur, m0, m1 - 1, 0, c3 - 1, 0, c2 - 1, qa, qb,
    KOKKOS_LAMBDA(const int b, const int k, const int j, const int q) {
      const int m = mb_(b), c = (q % (2*kPl))*np + (m*c3 + k)*c2 + j;
      p_(c,0) = cs_(m,0,k,j,q);
      p_(c,1) = cs_(m,1,k,j,q);
      for (int v = 2; dop && v < 5; ++v) {p_(c,v) = cs_(m,v,k,j,q);}
      if (dop) {p_(c,5) = ScBetaS(p_(c,2), p_(c,3), p_(c,4));}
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
  bool edge = false;
  for (int m = 0; m < nmb; ++m) {
    edge = edge || (vgd_x1lv[m] == lv && (T.edge(m,iu) != 0 || T.edge(m,i) != 0));
  }
  if (edge) {
    if (vgd_edl.extent_int(0) < vgd_shn[pp]) {RV_REALLOC(vgd_edl, vgd_shn[pp]);}
    if (!vgd_edn.is_allocated()) {
      vgd_edn = Kokkos::View<int, DevMemSpace>("vet_vgd_edn");
    }
    Kokkos::deep_copy(vgd_cur, vgd_edn, 0);
  }
  const ScOvSolve<0> s{edge, ScDop(), spe, n, nkj, nx2, wb, c2, c3, i,
                    (iu % (2*kPl))*np, (i % (2*kPl))*np, (i % (2*kPl))*no, vgd_shl[pp],
                    vgd_edl, vgd_edn, T.p, T.o, OvRay(this, pmy_pack, inw), vgd_i, ScTd(),
                    vgd_ov->Get(pp), ScOvReader(), vgd_mrt.c, vgd_ov->sw, cln_walk};
  const int c0 = vgd_shlv[pp][lv], c1 = vgd_shlv[pp][lv+1];
  // ray_jiang_lean_walk: the chord walk only in shells whose stencils hold a material edge
  // (the corner rule's flag of shells iu, i): there the line's segment misses a clump's
  // chi and S; elsewhere today's segment (RJW1 m35: no s/step cost; walking every shell
  // +75 %)
  const int wkj = edge ? ((vgd_jlx_mu >> 5) & 7) : 0;
  auto go = [&](auto sv) {
    sv.wkj = wkj;
    sv.wks = (vgd_jlx_mu & 512) != 0;
    ScOvLaunch(sv, vgd_cur, c0, c1, (vgd_jlx_mu & 4) != 0);
  };
  // a stretched theta / the full sphere (lean_g kernels only; else the general kernel):
  // ScOvRayC's chart, the full sphere also MixP (bit 16)
  if (vgd_jlx && vgd_sth && (vgd_jlx_mu & 2)) {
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
    if (vgd_pol) {
      if (lk) {goc(std::integral_constant<int, 30>{});} else {goc(std::integral_constant<int, 26>{});}
    } else {
      if (lk) {goc(std::integral_constant<int, 14>{});} else {goc(std::integral_constant<int, 10>{});}
    }
  } else if (vgd_jlx && (vgd_jlx_mu & 2) && (vgd_jlx_mu & 24)) {go(ScOvSolve<6>{s.edge,
      s.dop, s.spe, s.n, s.nkj, s.nx2, s.wb, s.c2, s.c3, s.i, s.pu, s.pi, s.oi, s.L, s.El,
      s.En, s.p, s.o, s.ray, s.vi, s.tdk, s.ovk, s.rd, s.br, s.fsw, s.wk});
  } else if (vgd_jlx && (vgd_jlx_mu & 24)) {go(ScOvSolve<5>{s.edge, s.dop, s.spe,
      s.n, s.nkj, s.nx2, s.wb, s.c2, s.c3, s.i, s.pu, s.pi, s.oi, s.L, s.El, s.En, s.p, s.o,
      s.ray, s.vi, s.tdk, s.ovk, s.rd, s.br, s.fsw, s.wk});
  } else if (vgd_jlx && (vgd_jlx_mu & 2)) {go(ScOvSolve<2>{s.edge, s.dop, s.spe, s.n,
      s.nkj, s.nx2, s.wb, s.c2, s.c3, s.i, s.pu, s.pi, s.oi, s.L, s.El, s.En, s.p, s.o,
      s.ray, s.vi, s.tdk, s.ovk, s.rd, s.br, s.fsw, s.wk});
  } else if (vgd_jlx) {go(ScOvSolve<1>{s.edge, s.dop, s.spe, s.n, s.nkj, s.nx2, s.wb,
      s.c2, s.c3, s.i, s.pu, s.pi, s.oi, s.L, s.El, s.En, s.p, s.o, s.ray, s.vi, s.tdk,
      s.ovk, s.rd, s.br, s.fsw, s.wk});
  } else {ScOvLaunch(s, vgd_cur, c0, c1);}
  return edge;
}

}  // namespace radvet
