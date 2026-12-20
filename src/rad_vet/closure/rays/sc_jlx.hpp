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
  // (LB: ray_jiang_lean_limb compiled in; a separate instantiation, so the lean
  // kernels without the key hold none of it)
  template <bool LB = false, class FQ>
  KOKKOS_INLINE_FUNCTION
  Real At(const int d, const Real ir, const Real cot, const Real ds, const bool trn,
          const Real Cc, const Real sc, const FQ &fq, const int i = -1,
          const int m = 0) const {
    const int dr = trn ? mi(d) : d;
    return (1.0 - Cc)*fq(dr) + G<LB>(d, ir, cot, ds, trn, sc, fq, i, m, Cc);
  }
  // At's gain part alone: sc (cmu Ibar + ds psi gain) from fq, one loop for either mu
  // rule: cmu = Cm (ray_jiang_lean_mu 1: the map's share) or Jiang's ds a_mu Lr/ds; a
  // turned ray: no mu part, its psi neighbour's mirror
  template <bool LB = false, class FQ>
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
    if constexpr (LB) {
    // (ray_jiang_lean_limb: the ring cut by the core's limb at the foot as two levels,
    // the ring cut by the turning mu its turned share from the mirror; built-once
    // weights lt, a few loads per reader)
    const int rr = rg(d);
    const int row = (lk && Cm >= 0.0 && i >= 1 && rr <= 7) ?
                    ((nl > 1) ? (xf(m) >> 3)*ni : 0) + i : -1;
    if (row >= 0 && lt(row,rr,4) > 0.0) {   // (one load: the reader's flag)
      const Real ft = lt(row,rr,0), wo = lt(row,rr,1), f1 = lt(row,rr,2);
      {
        const Real ik = fq(d);
        Real own = ik, low = ib;
        if (wo >= 0.0) {   // (ring rr straddles: its bottom part)
          const Real id = fmin(ib, ik);
          own = id + (ik - id)*wo;
        }
        if (f1 >= 0.0) {   // (ring rr+1 straddles: its top slice, lit as ring rr)
          Real il = ik, id = (ib - f1*il)/(1.0 - f1);
          if (id < 0.0) {il = ib/f1; id = 0.0;}
          if (il < ib) {il = ib; id = ib;}
          const Real pl = lt(row,rr,3);
          low = pl*il + (1.0 - pl)*id;
        }
        const Real g0 = sc*(cmu*low + ds*(rec.g(s,d)*fabs(cot)*ip)*ir) +
                        (1.0 - Cc)*(own - ik);
        if (!(ft > 0.0)) {return g0;}
        const Real at = (1.0 - Cc)*ik + g0;
        return (1.0 - ft)*at + ft*fq(mi(d)) - (1.0 - Cc)*ik;
      }
    }
    }
    return sc*(cmu*ib + ds*(rec.g(s,d)*fabs(cot)*ip)*ir);
  }
  // ray_jiang_lean_g (bit 2 of vgd_jlx_mu): the gain read at the foot's nearest corner
  // only (the light of index d still bilinear)
  bool gn = false;
  // ray_jiang_lean_limb (bit 8): the rings' mu cell edges (the first shell's split, the
  // marks); lt(row, r, 0..3) its built-once profile per Cm row and outward ring
  // (ScLocMuTable: ft, wo, f1, pl)
  bool lb = false;   // (limb: the core's limb edge, the first shell's split)
  bool tu = false;   // (ray_jiang_lean_turn: the turned share from the mirror)
  bool lk = false;   // (either: the table lt exists)
  Kokkos::Array<Real, 17> eg;
  DvceArray3D<Real> lt;
};

class RadiationVet;
// the helper of a run with ray_jiang_lean (off without it); makes ScJaTables once
// (rays/sc_ja_sweep.cpp)
ScJlx ScJlxMake(RadiationVet *pr);

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_JLX_HPP_
