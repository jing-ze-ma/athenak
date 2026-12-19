#ifndef RAD_VET_CLOSURE_RAYS_SC_JANG_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_JANG_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_jang.hpp
//! \brief rad_vet/ray_jiang: the angular reconstruction, one policy shared by pass A (the
//! loss in the segment's exponent, the gain at the foot) and pass B (the gain in the
//! cell), so that both see the same A_d and Q_d.
//!
//! Advective form per direction d (ring r, node k):
//!   Aterm_d = (1/r)[a_hi (F_hi - I_d) - a_lo (F_lo - I_d)]/W_r
//!           + [v_hi (G_hi - I_d) - v_lo (G_lo - I_d)]/dpsi_r,
//! split as Aterm_d = Q_d - A_d I_d with A_d >= 0 (the part implicit in I_d) and Q_d
//! from directions final when read.  ord 1 (first-order upwind, DISCRETIZATION.txt v1):
//! A_d = (amu_r + g_d |cot|)/r, Q_d = (amu_r Ibar_{r+1} + g_d |cot| I_up)/r.
//! Later orders (a4ef: the lagged defect D_d = Aterm_HO(I^n) - Aterm_1(I^n), Q_d -= D_d,
//! or the implicit upwind-linear LUD with a changed A_d) are new branches of Loss and
//! Gain on more tables; the callers do not change.

#include "athena.hpp"

namespace radvet {

struct ScJaRec {
  int ord = 1;
  DvceArray1D<Real> amu;     // (ring): (1 - e_lo^2)/W_r
  DvceArray2D<Real> g, ow;   // (s, d): sin(zeta)|sin psi_f|/dpsi (s 0: cot > 0); (d, e)
  DvceArray2D<int> up, oi;   // (s, d): the psi-upwind node (-1: none); (d, e) ring r+1's

  KOKKOS_INLINE_FUNCTION
  static int S(const Real cot) {return (cot > 0.0) ? 0 : 1;}

  // the mirror of direction q (ring 15 - r, the same node: mu -> -mu); off: the rings'
  // first directions
  template <class O>
  KOKKOS_INLINE_FUNCTION
  static int Mirror(const int q, const O &off) {
    int r = 0;
    while (r < 15 && off[r + 1] <= q) {++r;}
    return off[15 - r] + (q - off[r]);
  }

  // A_d with the path factor ir (1/r at a point; the straight chord's int ds/r over its
  // length, Lr/ds), cot theta cot; mu: the mu term on (off: a turned ray)
  KOKKOS_INLINE_FUNCTION
  Real Loss(const int d, const int rr, const Real ir, const Real cot,
            const bool mu = true) const {
    return ((mu ? amu(rr) : 0.0) + g(S(cot), d)*fabs(cot))*ir;
  }

  // Q_d from the values fv(q) of the other directions at the same place (a cell, or a
  // foot's interpolated read), the same factors as Loss
  template <class F>
  KOKKOS_INLINE_FUNCTION
  Real Gain(const int d, const int rr, const Real ir, const Real cot, const F &fv,
            const bool mu = true) const {
    const int s = S(cot);
    Real ib = 0.0;
    for (int e = 0; mu && e < 4; ++e) {
      const int q = oi(d,e);
      if (q < 0) {break;}
      ib += ow(d,e)*fv(q);
    }
    const int u = up(s,d);
    const Real ip = (u >= 0) ? fv(u) : 0.0;
    return ((mu ? amu(rr)*ib : 0.0) + g(s,d)*fabs(cot)*ip)*ir;
  }
};

// Gain's stencil of one direction held in registers (pass A reads it at the foot's four
// corners: the tables once, not per corner); mi: the directions' mirrors (a turned ray
// reads them), used when trn.  The same arithmetic as ScJaRec::Gain: bitwise
struct ScJaGs {
  int q[4], u, nq;
  Real w[4], am, gc, ir;
  bool mu;
  KOKKOS_INLINE_FUNCTION ScJaGs() : u(-1), nq(0), am(0.0), gc(0.0), ir(0.0), mu(false) {}
  template <class MI>
  KOKKOS_INLINE_FUNCTION
  ScJaGs(const ScJaRec &rc, const int d, const int rr, const Real ir_, const Real cot,
         const bool mu_, const bool trn, const MI &mi) : nq(0), ir(ir_), mu(mu_) {
    const int s = ScJaRec::S(cot);
    for (int e = 0; e < 4; ++e) {
      q[e] = 0;
      w[e] = 0.0;
    }
    if (mu) {
      for (int e = 0; e < 4; ++e) {
        const int qq = rc.oi(d,e);
        if (qq < 0) {break;}
        q[e] = trn ? mi(qq) : qq;
        w[e] = rc.ow(d,e);
        nq = e + 1;
      }
    }
    const int uu = rc.up(s,d);
    u = (uu >= 0) ? (trn ? mi(uu) : uu) : -1;
    am = mu ? rc.amu(rr) : 0.0;
    gc = rc.g(s,d)*fabs(cot);
  }
  template <class F>
  KOKKOS_INLINE_FUNCTION
  Real operator()(const F &fv) const {
    Real ib = 0.0;
    for (int e = 0; e < 4; ++e) {
      if (e < nq) {ib += w[e]*fv(q[e]);}
    }
    const Real ip = (u >= 0) ? fv(u) : 0.0;
    return ((mu ? am*ib : 0.0) + gc*ip)*ir;
  }
};

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_JANG_HPP_
