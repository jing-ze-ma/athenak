#ifndef RAD_VET_RAYS_SC_FOOT_HPP_
#define RAD_VET_RAYS_SC_FOOT_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_foot.hpp
//! \brief the Cartesian slab's upwind foot: the conservative PLM remap of the upwind
//! plane.
//!
//! Along an ordinate I is constant; the step from one x1 plane to the next translates the
//! plane's photons by the constant shift sh = dx1 n_2 / (|n_1| dx2) (x3 alike).  The
//! bilinear value at fraction a is the donor-cell remap: photon-exact but first order (a
//! shadow edge spreads over sqrt(N a (1 - a)) cells).  The PLM remap with van Leer slopes
//! s adds a (1 - a)/2 (s_a - s_b) per transverse direction: second order, TVD, still in
//! flux form, since its part a (1 - a)/2 s_a crosses the low face of the reading cell.
//! The slab's face sums (ScSlabFaceSum) carry that same flux, so the moment face fluxes
//! are the rays' own (closure consistency).  ip(dk, dj): I at (ka + dk, ja + dj) of the
//! upwind plane, (ka, ja) the stencil base; pl(dk, dj): that cell is a plain cell (not
//! beyond a vacuum face).  Where a read is not plain, the bilinear foot (0) stays.
//! pos (ray_foot = overlap): a donor's two slopes scaled together to |s_2| + |s_3| <= 2 I
//! so that I >= 0 in 3-D too, and the zeros beyond a vacuum face count as plain cells, so
//! that the light is kept beside it.

#include "athena.hpp"

namespace radvet {

// van Leer (harmonic) slope
KOKKOS_INLINE_FUNCTION
Real ScVlSlope(const Real dl, const Real dr) {
  return (dl*dr > 0.0) ? 2.0*dl*dr/(dl + dr) : 0.0;
}

// the cells the remap reads beyond the 2 x 2 stencil are plain
template <class PL>
KOKKOS_INLINE_FUNCTION
bool ScFootPlain(const PL &pl, const bool thrd) {
  bool ok = pl(0,-1) && pl(0,2);
  if (thrd) {
    ok = ok && pl(1,-1) && pl(1,2) && pl(-1,0) && pl(2,0) && pl(-1,1) && pl(2,1);
  }
  return ok;
}

// the remap's correction dv of the foot value (on every corner) and its low-face fluxes
// fl[0] (x2), fl[1] (x3); fractions a2, a3 of the foot in the stencil
template <class IP>
KOKKOS_INLINE_FUNCTION
Real ScPlmFoot(const IP &ip, const Real a2, const Real a3, const bool thrd, Real fl[2],
               const bool pos) {
  const Real k2 = 0.5*a2*(1.0 - a2), k3 = 0.5*a3*(1.0 - a3);
  if (pos) {
    Real dv = 0.0;
    fl[0] = fl[1] = 0.0;
    for (int q = 0; q < (thrd ? 4 : 2); ++q) {
      const int j = q % 2, k = q/2;
      const Real u = ip(k,j);
      Real s = ScVlSlope(u - ip(k,j-1), ip(k,j+1) - u);
      Real t = thrd ? ScVlSlope(u - ip(k-1,j), ip(k+1,j) - u) : 0.0;
      // (2^-50 below the bound: no round-off below zero)
      const Real h = 0.5*(fabs(s) + fabs(t)), b = u*(1.0 - 8.9e-16);
      const Real l = (h > b) ? b/h : 1.0;
      s *= l*k2*(k ? a3 : (1.0 - a3));
      t *= l*k3*(j ? a2 : (1.0 - a2));
      dv += (j ? -s : s) + (k ? -t : t);
      fl[0] += j ? 0.0 : s;
      fl[1] += k ? 0.0 : t;
    }
    return dv;
  }
  const Real c00 = ip(0,0), c01 = ip(0,1);
  const Real s0 = ScVlSlope(c00 - ip(0,-1), c01 - c00);
  Real dv = (1.0 - a3)*k2*(s0 - ScVlSlope(c01 - c00, ip(0,2) - c01));
  fl[0] = (1.0 - a3)*k2*s0;
  fl[1] = 0.0;
  if (thrd) {
    const Real c10 = ip(1,0), c11 = ip(1,1);
    const Real s1 = ScVlSlope(c10 - ip(1,-1), c11 - c10);
    dv += a3*k2*(s1 - ScVlSlope(c11 - c10, ip(1,2) - c11));
    fl[0] += a3*k2*s1;
    const Real t0 = ScVlSlope(c00 - ip(-1,0), c10 - c00);
    const Real t1 = ScVlSlope(c01 - ip(-1,1), c11 - c01);
    dv += (1.0 - a2)*k3*(t0 - ScVlSlope(c10 - c00, ip(2,0) - c10));
    dv += a2*k3*(t1 - ScVlSlope(c11 - c01, ip(2,1) - c11));
    fl[1] = (1.0 - a2)*k3*t0 + a2*k3*t1;
  }
  return dv;
}

}  // namespace radvet

#endif  // RAD_VET_RAYS_SC_FOOT_HPP_
