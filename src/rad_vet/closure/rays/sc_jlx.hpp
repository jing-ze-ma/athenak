#ifndef RAD_VET_CLOSURE_RAYS_SC_JLX_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_JLX_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_jlx.hpp
//! \brief rad_vet/ray_jiang_lean: Jiang's ray on today's sweep.  vgd_dir holds the 126 GLL
//! directions' LOCAL components (mu, mu_theta, mu_phi, w) in each cell's (e_r, e_theta,
//! e_phi) (ScLocSet); a reader's Cartesian n is its cell's (N); the foot reads the same
//! index d (a turned ray, typ 3: the mirror Mir(d), mu -> -mu, final after the inward
//! pass); the cell's curvature is Jiang's (2021) first-order upwind angular flux, taken
//! explicitly at the foot (ray_jiang_ang = exp's, rays/sc_ja_sweep.cpp):
//!   I_foot' = (1 - Cc) I_d,foot + sc ds Gain(neighbours at the foot),
//!   C = Loss ds (path factor ir = Lr/ds, ChordLr), Cc = min(C, 1), sc = 1/C where C > 1.
//! One device helper shared by the plain-shell kernel (vet_foot_shell) and the general
//! kernel (sc_sph_sweep_body.inc), so both see the same arithmetic.

#include <cmath>

#include <Kokkos_Core.hpp>

#include "athena.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"
#include "rad_vet/closure/rays/sc_jang.hpp"

namespace radvet {

// the limb-ring profile out of line (CUDA: no registers in the lean kernels' common path)
#if defined(__CUDACC__)
#define SC_JLX_NOINLINE __noinline__
#else
#define SC_JLX_NOINLINE __attribute__((noinline))
#endif

// ray_jiang_lean_limb: the reader ring rr's own part and ring rr+1's part as sub-interval
// means of a two-level profile in the foot ring that straddles the core's limb mu_c
// (dark below, lit above, the ring's |mu| dmu mean kept); ik, ib: ring rr's and rr+1's
// values at the foot; r, ru: the reader's and the foot's radii; rc: the core radius;
// eg: the rings' mu cell edges (eg[q] the top of ring q).  Returns false (own, low
// untouched) where neither ring straddles mu_c
SC_JLX_NOINLINE KOKKOS_FUNCTION
inline bool ScJlxEdge(const int rr, const Real r, const Real ru, const Real rc,
                      const Kokkos::Array<Real, 17> &eg, const Real ik, const Real ib,
                      Real &own, Real &low) {
  if (rr > 7) {return false;}
  const Real qc = rc/ru, mc = sqrt(fmax(1.0 - qc*qc, 0.0));
  const Real b = eg[rr], a = eg[rr + 1], a1 = eg[rr + 2];
  const bool sk = (a < mc && mc < b), sk1 = (rr < 7 && a1 < mc && mc < a);
  if (!sk && !sk1) {return false;}
  auto fm = [](const Real x) {return 0.5*x*fabs(x);};          // (int |mu| dmu)
  const Real s2 = (r/ru)*(r/ru);
  auto back = [&](const Real x) {return sqrt(fmax(1.0 - s2*(1.0 - x*x), 0.0));};
  // (the |mu| dmu mean over [lo, hi] of a ring lit (il) above mc, dark (id) below)
  auto part = [&](const Real il, const Real id, const Real lo, const Real hi) {
    const Real ml = fmax(fm(hi) - fm(fmax(lo, mc)), 0.0);
    const Real md = fmax(fm(fmin(hi, mc)) - fm(lo), 0.0);
    return (ml + md > 0.0) ? (il*ml + id*md)/(ml + md) : il;
  };
  if (sk) {   // ring rr straddles: its bottom part [a, image of b]
    const Real fl = (fm(b) - fm(mc))/(fm(b) - fm(a));
    const Real id = fmin(ib, ik), il = id + (ik - id)/fl;
    own = part(il, id, a, fmax(fmin(back(b), b), a));
  }
  if (sk1) {   // ring rr+1 straddles: its top slice [image of a, a]
    const Real fl = (fm(a) - fm(mc))/(fm(a) - fm(a1));
    Real il = ik, id = (ib - fl*il)/(1.0 - fl);
    if (id < 0.0) {il = ib/fl; id = 0.0;}
    if (il < ib) {il = ib; id = ib;}
    const Real ap = back(a);
    if (ap >= a1) {
      low = part(il, id, ap, a);
    } else {   // (the image reaches below ring rr+1: that part at the dark level)
      const Real mi = fm(a) - fm(a1), mo = fm(a1) - fm(ap);
      low = (part(il, id, a1, a)*mi + id*mo)/(mi + mo);
    }
  }
  return true;
}

// ray_jiang_lean_limb: the share (|mu| dmu) of reader ring rr's cell below the turning mu
// mu_t = sqrt(1 - ru^2/r^2): lines that turn inside the reader's shell and never reach the
// foot's shell (the exact map has no image for them; its table renormalizes them away),
// 0 where the ring does not straddle mu_t
SC_JLX_NOINLINE KOKKOS_FUNCTION
inline Real ScJlxTurn(const int rr, const Real r, const Real ru,
                      const Kokkos::Array<Real, 17> &eg) {
  if (rr > 7) {return 0.0;}
  const Real q = ru/r, mt = sqrt(fmax(1.0 - q*q, 0.0));
  const Real b = eg[rr], a = eg[rr + 1];
  if (!(a < mt && mt < b)) {return 0.0;}
  auto fm = [](const Real x) {return 0.5*x*fabs(x);};
  return (fm(mt) - fm(a))/(fm(b) - fm(a));
}

struct ScJlx {
  bool on = false;
  int wb = 0;
  ScJaRec rec;                 // (ScJaTables: amu, g, ow, up, oi)
  DvceArray1D<int> rg, mi;     // (d): its ring; its mirror (ring 15 - r, the same node)
  DvceArray2D<Real> dir;       // (vgd_dir: local mu, mt, mp, w)
  DvceArray4D<Real> tg;        // (vgd_trig (m, k - wb, j - wb, {st, ct, sp, cp}))
  // ray_jiang_lean_mu 1: cm(i, ring) the share of the ring's mu cell that the exact vacuum
  // map sends below the ring (into ring r + 1's psi cells, ow; the rings further down
  // folded into r + 1), replacing Jiang's a_mu Lr; < 0: no image (a turning ring), a_mu Lr
  bool mr = false;
  DvceArray2D<Real> cm;      // (rows lv ni + i: x1 level lv's shell i, ScLocMuTable's)
  int ni = 0, nl = 1;
  DvceArray1D<int> xf;       // (vgd_x1f: the block's level in bits 3..)

  // a reader's Cartesian direction at band cell (m, k, j)
  KOKKOS_INLINE_FUNCTION
  void N(const int m, const int k, const int j, const int d, Real &nx, Real &ny,
         Real &nz) const {
    ScLocCart(dir(d,0), dir(d,1), dir(d,2), tg(m,k-wb,j-wb,0), tg(m,k-wb,j-wb,1),
              tg(m,k-wb,j-wb,2), tg(m,k-wb,j-wb,3), nx, ny, nz);
  }
  KOKKOS_INLINE_FUNCTION bool In(const int d) const {return dir(d,0) < 0.0;}
  KOKKOS_INLINE_FUNCTION int Mir(const int d) const {return mi(d);}

  // int ds/r over the straight chord from the foot (radius rf, the line's mu there muf)
  // to the cell (r, mu), without the radial ray's cancellation (ScJaSolve::ChordLr)
  KOKKOS_INLINE_FUNCTION
  static Real ChordLr(const Real r, const Real mu, const Real rf, const Real muf) {
    return (mu < 0.0) ? log((rf - rf*muf)/(r - r*mu)) : log((r + r*mu)/(rf + rf*muf));
  }

  // the foot's mix factors of reader d: path factor ir (Lr/ds), cot theta of the reader's
  // cell, chord ds, trn (typ 3: no mu term, mirrors read)
  KOKKOS_INLINE_FUNCTION
  void Mix(const int d, const Real ir, const Real cot, const Real ds, const bool trn,
           Real &Cc, Real &sc, const int i = -1, const int m = 0) const {
    const Real Cm = Cmu(d, i, m, trn);
    const Real Cx = (Cm >= 0.0) ? (Cm + rec.Loss(d, rg(d), ir, cot, false)*ds)
                                : rec.Loss(d, rg(d), ir, cot, !trn)*ds;
    Cc = fmin(Cx, 1.0);
    sc = (Cx > 1.0) ? 1.0/Cx : 1.0;
  }
  // (the exact map's share, or -1: Jiang's rate)
  KOKKOS_INLINE_FUNCTION
  Real Cmu(const int d, const int i, const int m, const bool trn) const {
    if (!(mr && !trn && i >= 0)) {return -1.0;}
    return cm(((nl > 1) ? (xf(m) >> 3)*ni : 0) + i, rg(d));
  }

  // the mixed foot light at one place from that place's values fq(q) (q: the index read,
  // the mirror already taken for a turned ray): (1 - Cc) I_d + sc ds Gain
  template <class FQ>
  KOKKOS_INLINE_FUNCTION
  Real At(const int d, const Real ir, const Real cot, const Real ds, const bool trn,
          const Real Cc, const Real sc, const FQ &fq, const int i = -1,
          const int m = 0) const {
    const int dr = trn ? mi(d) : d;
    return (1.0 - Cc)*fq(dr) + G(d, ir, cot, ds, trn, sc, fq, i, m, Cc);
  }
  // At's gain part alone: sc (cmu Ibar + ds psi gain) from fq, one loop for either mu
  // rule: cmu = Cm (ray_jiang_lean_mu 1: the map's share) or Jiang's ds a_mu Lr/ds; a
  // turned ray: no mu part, its psi neighbour's mirror
  template <class FQ>
  KOKKOS_INLINE_FUNCTION
  Real G(const int d, const Real ir, const Real cot, const Real ds, const bool trn,
         const Real sc, const FQ &fq, const int i = -1, const int m = 0,
         const Real Cc = 1.0) const {
    const Real Cm = Cmu(d, i, m, trn);
    const Real cmu = trn ? 0.0 : ((Cm >= 0.0) ? Cm : ds*rec.amu(rg(d))*ir);
    Real ib = 0.0;
    for (int e = 0; !trn && e < 4; ++e) {
      const int q = rec.oi(d,e);
      if (q < 0) {break;}
      ib += rec.ow(d,e)*fq(q);
    }
    const int s = ScJaRec::S(cot), u = rec.up(s,d);
    const Real ip = (u >= 0) ? fq(trn ? mi(u) : u) : 0.0;
    // (ray_jiang_lean_limb: the limb ring's parts as two levels; the own part's change
    // enters with At's weight 1 - Cc)
    if (lb && Cm >= 0.0 && i >= 1 && rg(d) <= 7) {
      // (an inline test on squares first: the out-of-line profile only for a ring that
      // straddles the core's limb at the foot or the turning mu)
      const int rr = rg(d);
      const Real r = x1v(m,i), ru = x1v(m,i-1);
      const Real mc2 = 1.0 - (rc*rc)/(ru*ru), mt2 = 1.0 - (ru*ru)/(r*r);
      const Real b2 = eg[rr]*eg[rr], a2 = eg[rr + 1]*eg[rr + 1];
      const Real c2 = (rr < 7) ? eg[rr + 2]*eg[rr + 2] : a2;
      const bool cut = (a2 < mc2 && mc2 < b2) || (c2 < mc2 && mc2 < a2) ||
                       (a2 < mt2 && mt2 < b2);
      const Real ik = cut ? fq(d) : 0.0;
      Real own = ik, low = ib;
      const bool ed = cut && ScJlxEdge(rr, r, ru, rc, eg, ik, ib, own, low);
      // (the ring's turning share: its lines that turn in the reader's shell take the
      // mirror's light at the foot, not the image's)
      // (a foot in the x1 ghost shell, the first shell of an upper level: its band holds
      // the hand-over pass's directions only, so no mirror read there)
      const Real ft = (cut && i - 1 >= is) ? ScJlxTurn(rr, r, ru, eg) : 0.0;
      if (ed || ft > 0.0) {
        const Real g0 = sc*(cmu*low + ds*(rec.g(s,d)*fabs(cot)*ip)*ir) +
                        (1.0 - Cc)*(own - ik);
        if (!(ft > 0.0)) {return g0;}
        const Real at = (1.0 - Cc)*ik + g0;
        return (1.0 - ft)*at + ft*fq(mi(d)) - (1.0 - Cc)*ik;
      }
    }
    return sc*(cmu*ib + ds*(rec.g(s,d)*fabs(cot)*ip)*ir);
  }
  // ray_jiang_lean_g (bit 2 of vgd_jlx_mu): the gain read at the foot's nearest corner
  // only (the light of index d still bilinear)
  bool gn = false;
  // ray_jiang_lean_limb (bit 8): the core's limb as a known edge (ScJlxEdge): the rings'
  // mu cell edges, the cell radii, the core radius (the mesh's x1min)
  bool lb = false;
  Kokkos::Array<Real, 17> eg;
  DvceArray2D<Real> x1v;
  Real rc = 0.0;
  int is = 0;   // (the first active cell: a foot in the x1 ghost reads no mirror)
};

// ray_jiang_lean_limb's radii from the caller's pack (the cell radii, the core radius)
template <class PK>
inline void ScJlxRadii(ScJlx &x, PK *pp) {
  if (!x.lb) {return;}
  x.x1v = pp->pcoord->x1v;
  x.rc = pp->pmesh->mesh_size.x1min;
  x.is = pp->pmesh->mb_indcs.is;
}

class RadiationVet;
// the helper of a run with ray_jiang_lean (off without it); makes ScJaTables once
// (rays/sc_ja_sweep.cpp)
ScJlx ScJlxMake(RadiationVet *pr);

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_JLX_HPP_
