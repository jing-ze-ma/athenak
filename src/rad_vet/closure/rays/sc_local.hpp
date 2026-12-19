#ifndef RAD_VET_CLOSURE_RAYS_SC_LOCAL_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_LOCAL_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_local.hpp
//! \brief ray_local (spherical polar): directions fixed in each cell's own frame
//! (e_r, e_theta, e_phi), light moved between them by angular advection, done
//! semi-Lagrangian: a ray of local direction d arriving at a cell left the upwind shell
//! along the same straight line, whose direction there, in the foot's own frame, is
//! (alpha', psi'); its intensity is interpolated in angle on the foot's direction grid.
//!
//! The grid: 16 rings in alpha = acos(n . e_r) at the Gauss-Lobatto-Legendre nodes in
//! mu (both radial directions exact), 1, 4, 6, 8, 10, 10, 12, 12 directions per ring
//! from mu = +1 to the equator and the mirror below (126); psi = atan2(n . e_phi,
//! n . e_theta) at (k + 1/2) 2 pi/N_r.  Weights: the ring's GLL weight / 2 N_r.  Exact
//! for 1, n, nn; every ring even, so psi -> -psi, pi - psi, psi + pi are permutations.
//! Directions 0 .. 62 outward (mu > 0), 63 .. 125 inward, ring by ring.

#include <cmath>

#include "athena.hpp"

namespace radvet {

struct ScLocGrid {
  // (enumerators, not static constexpr members: prvalues, never odr-used in device code)
  enum : int {kR = 16,   // rings
              kIn = 8};  // the first inward ring
  Kokkos::Array<int, kR + 1> off;   // first direction of ring r (off[kR] = n)
  Kokkos::Array<int, kR> nr;        // directions in ring r
  Kokkos::Array<Real, kR> al;       // the ring's alpha
  int ord = 2;                      // 1: bilinear; 2: limited quadratic (alpha, psi)

  // ring r's value at azimuth psi; fv(d) the intensity of direction d
  template <class F>
  KOKKOS_INLINE_FUNCTION
  Real Ring(const int r, const Real psi, const F &fv) const {
    const int nn = nr[r], o = off[r];
    if (nn == 1) {return fv(o);}
    Real u = psi*(nn/(2.0*M_PI)) - 0.5;
    u -= nn*floor(u/nn);   // [0, nn)
    if (ord == 1) {
      int k0 = static_cast<int>(floor(u));
      const Real f = u - k0;
      k0 = (k0 >= nn) ? (k0 - nn) : k0;
      const int k1 = (k0 + 1 == nn) ? 0 : (k0 + 1);
      return (1.0 - f)*fv(o + k0) + f*fv(o + k1);
    }
    int kc = static_cast<int>(floor(u + 0.5));
    const Real s = u - kc;   // [-1/2, 1/2)
    kc = (kc >= nn) ? (kc - nn) : kc;
    const int km = (kc == 0) ? (nn - 1) : (kc - 1), kp = (kc + 1 == nn) ? 0 : (kc + 1);
    const Real v0 = fv(o + kc), vm = fv(o + km), vp = fv(o + kp);
    const Real q = v0 + 0.5*s*(vp - vm) + 0.5*s*s*(vp - 2.0*v0 + vm);
    const Real vb = (s >= 0.0) ? vp : vm;   // (the bracket's other node)
    return fmin(fmax(q, fmin(v0, vb)), fmax(v0, vb));
  }

  // ray_local_cons: ring r's light read conservatively at the psi cell [psi - hw, psi + hw]
  // (the reader's psi cell carried to the foot): the mean over it of the ring's light,
  // linear in psi within each node's cell (2 pi/N_r about the node, central slopes; the
  // nodes' values taken as cell means by their point-to-mean shift f''/24), then back to
  // the reader's point value (- f'' (2h)^2/24 over its width 2h in node cells): the shift
  // (4h^2 - 1)/24 times the ring's second difference at the cell's centre; the result
  // within the touched nodes' values.  Every node's light is taken once over the readers
  // whose psi cells tile its ring (the point read Ring takes the nodes unevenly between
  // rings of different counts); the shifts' sum over a ring is ~0.  hw >= pi: the ring's
  // mean
  template <class F>
  KOKKOS_INLINE_FUNCTION
  Real RingC(const int r, const Real psi, const Real hw, const F &fv) const {
    const int nn = nr[r], o = off[r];
    if (nn == 1) {return fv(o);}
    if (hw >= M_PI*(1.0 - 1.0e-12)) {
      Real s = 0.0;
      for (int k = 0; k < nn; ++k) {s += fv(o + k);}
      return s/nn;
    }
    const Real dl = nn/(2.0*M_PI);
    Real u = psi*dl - 0.5;
    u -= nn*floor(u/nn);   // [0, nn)
    const Real h = hw*dl;
    const int c0 = static_cast<int>(floor(u - h + 0.5));
    const int c1 = static_cast<int>(floor(u + h + 0.5));
    const int cc = static_cast<int>(floor(u + 0.5));   // (the cell holding the centre)
    // (a window along the cells: each node's value read once; c0 >= -2, c1 < nn + 2)
    auto wr = [nn](const int c) {return (c < 0) ? (c + nn) : ((c >= nn) ? (c - nn) : c);};
    Real vm = fv(o + wr(wr(c0 - 1))), v0 = fv(o + wr(c0));
    Real v = 0.0, f2 = 0.0, lo = v0, hi = v0;
    for (int c = c0; c <= c1; ++c) {
      const Real vp = fv(o + wr(wr(c + 1)));
      const Real x0 = fmax(u - h, c - 0.5) - c, x1 = fmin(u + h, c + 0.5) - c;
      if (x1 > x0) {
        v += (x1 - x0)*(v0 + 0.25*(vp - vm)*(x0 + x1));
        lo = fmin(lo, v0);
        hi = fmax(hi, v0);
      }
      if (c == cc) {f2 = vp - 2.0*v0 + vm;}
      vm = v0;
      v0 = vp;
    }
    const Real q = v/(2.0*h) - f2*(4.0*h*h - 1.0)*(1.0/24.0);
    return fmin(fmax(q, lo), hi);
  }
  // Ring (hw < 0) or RingC (hw > 0: ray_local_cons)
  template <class F>
  KOKKOS_INLINE_FUNCTION
  Real RingX(const int r, const Real psi, const Real hw, const F &fv) const {
    return (hw > 0.0) ? RingC(r, psi, hw, fv) : Ring(r, psi, fv);
  }

  // the intensity at (alpha, psi); inonly: only the inward rings (r >= kIn) are read;
  // hw > 0 (ray_local_cons): each ring's light by RingC over the psi cell psi +- hw
  template <class F>
  KOKKOS_INLINE_FUNCTION
  Real At(Real a, const Real psi, const bool inonly, const F &fv,
          const Real hw = -1.0) const {
    const Real lo = inonly ? al[kIn] : 0.0;
    a = fmin(fmax(a, lo), al[kR - 1]);
    int r0 = inonly ? kIn : 0;
    while (r0 < kR - 2 && al[r0 + 1] <= a) {++r0;}
    const Real t = (a - al[r0])/(al[r0 + 1] - al[r0]);
    if (ord == 1) {
      return (1.0 - t)*RingX(r0, psi, hw, fv) + t*RingX(r0 + 1, psi, hw, fv);
    }
    // three rings about the nearest: across a pole the ring beyond it at psi + pi
    // (extended alpha -al[1], 2 pi - al[kR - 2]); inward only: one-sided at the equator
    int rc = (t < 0.5) ? r0 : (r0 + 1);
    if (inonly && rc - 1 < kIn) {rc = kIn + 1;}
    Real x[3], v[3];
    for (int q = 0; q < 3; ++q) {
      const int r = rc - 1 + q;
      if (r < 0) {
        x[q] = -al[1];
        v[q] = RingX(1, psi + M_PI, hw, fv);
      } else if (r > kR - 1) {
        x[q] = 2.0*M_PI - al[kR - 2];
        v[q] = RingX(kR - 2, psi + M_PI, hw, fv);
      } else {
        x[q] = al[r];
        v[q] = RingX(r, psi, hw, fv);
      }
    }
    const Real l0 = (a - x[1])*(a - x[2])/((x[0] - x[1])*(x[0] - x[2]));
    const Real l1 = (a - x[0])*(a - x[2])/((x[1] - x[0])*(x[1] - x[2]));
    const Real l2 = (a - x[0])*(a - x[1])/((x[2] - x[0])*(x[2] - x[1]));
    const Real qv = l0*v[0] + l1*v[1] + l2*v[2];
    // (clipped to the bracket's two rings, both among the three)
    // (selected, not indexed at run time: v stays in registers)
    const int ib = r0 - (rc - 1);   // (0 or 1)
    const Real b0 = (ib == 0) ? v[0] : ((ib == 1) ? v[1] : v[2]);
    const Real b1 = (ib == 0) ? v[1] : v[2];
    return fmin(fmax(qv, fmin(b0, b1)), fmax(b0, b1));
  }
};

// the direction's Cartesian components from its local ones (mu_r, mu_theta, mu_phi) at
// (sin, cos theta; sin, cos phi)
KOKKOS_INLINE_FUNCTION
void ScLocCart(const Real a, const Real b, const Real c, const Real st, const Real ct,
               const Real sp, const Real cp, Real &nx, Real &ny, Real &nz) {
  nx = a*st*cp + b*ct*cp - c*sp;
  ny = a*st*sp + b*ct*sp + c*cp;
  nz = a*ct - b*st;
}

// a direction's Cartesian components from its local ones in the basis e (rows e_r,
// e_theta, e_phi in Cartesian components, LocalBasis)
KOKKOS_INLINE_FUNCTION
void ScLocCartE(const Real l0, const Real l1, const Real l2, const Real e[3][3],
                Real n[3]) {
  for (int c = 0; c < 3; ++c) {n[c] = l0*e[0][c] + l1*e[1][c] + l2*e[2][c];}
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_LOCAL_HPP_
