#ifndef RAD_VET_CLOSURE_RAYS_SC_JLX_MAP_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_JLX_MAP_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_jlx_map.hpp
//! \brief ray_jiang_lean's geometry pieces, shared by every geometry.  A local frame is
//! (e_r, e_1, e_2), right-handed, e_1 the unit projection of a fixed axis a against
//! r_hat (sp: a = -z, e_1 = e_theta; cubed sphere: a = the panel's b axis since
//! 65e5d2020, rays/sc_loc_frame.hpp; Cartesian: no turn, the slab's own sweep).
//!  - The angular coefficient: along a straight line the frame turns about e_r at the
//!    rate (de_1 . e_2)/ds = c (n . e_2)/r, c = -(a . r_hat)/sqrt(1 - (a . r_hat)^2)
//!    (sp: c = cot theta).  ScJlx::Mix / At / G take c where sp passes cot theta.
//!  - A frame jump (a cubed-sphere seam; sp's pole: psi -> psi + pi): two frames at one
//!    point share e_r and differ by a turn beta about it; a light read in a frame turned
//!    by beta is I(r, psi - beta), linear in psi on the ring (ScJlxShift; exact for a
//!    whole number of nodes).

#include <math.h>

#include <Kokkos_Core.hpp>

#include "athena.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"

namespace radvet {

// the angular coefficient c of a frame whose e_1 is the unit projection of axis a, at
// the unit vector rh
KOKKOS_INLINE_FUNCTION
Real ScJlxCoef(const Real a[3], const Real rh[3]) {
  const Real ar = a[0]*rh[0] + a[1]*rh[1] + a[2]*rh[2];
  return -ar/sqrt(fmax(1.0 - ar*ar, 1.0e-300));
}

// the cubed sphere's: panel p's at the unit vector rh
KOKKOS_INLINE_FUNCTION
Real ScJlxCoefCs(const int p, const Real rh[3]) {
  Real a[3], b[3], nn[3];
  cubed_sphere::PanelFrame(p, a, b, nn);
  (void) a;
  // (the axis of ScLocCsFrame's e_1: b, USER 12-20 65e5d2020; a here turned every cs
  // lean ray's psi at the old frame's rate)
  return ScJlxCoef(b, rh);
}

// the turn beta of frame q's e_1 in frame p's (e_1, e_2) at the unit vector rh (both
// cubed-sphere panel frames there): a direction's psi_q = psi_p - beta
KOKKOS_INLINE_FUNCTION
Real ScJlxTurnCs(const int p, const int q, const Real rh[3]) {
  Real ep[3][3], eq[3][3];
  ScLocCsFrame(p, rh, ep);
  ScLocCsFrame(q, rh, eq);
  const Real c = eq[1][0]*ep[1][0] + eq[1][1]*ep[1][1] + eq[1][2]*ep[1][2];
  const Real s = eq[1][0]*ep[2][0] + eq[1][1]*ep[2][1] + eq[1][2]*ep[2][2];
  return atan2(s, c);
}

// the 126-direction set's ring offsets (ring r: directions off[r] .. off[r+1] - 1, node
// k at psi_k = (k + 1/2) 2 pi / N_r, ScLocSet)
struct ScJlxRings {
  // (a switch, not a member array: a run-time index into a functor's array puts it on the
  // stack)
  KOKKOS_INLINE_FUNCTION
  static int Off(const int r) {
    switch (r) {
      case 0: return 0;     case 1: return 1;     case 2: return 5;     case 3: return 11;
      case 4: return 19;    case 5: return 29;    case 6: return 39;    case 7: return 51;
      case 8: return 63;    case 9: return 75;    case 10: return 87;   case 11: return 97;
      case 12: return 107;  case 13: return 115;  case 14: return 121;  case 15: return 125;
      default: return 126;
    }
  }
  KOKKOS_FORCEINLINE_FUNCTION
  static int Ring(const int q) {
    int r = 0;
#pragma unroll
    for (int t = 1; t < 16; ++t) {r += (q >= Off(t)) ? 1 : 0;}
    return r;
  }
  // index d's value in a frame turned by beta from the one read in: the read at
  // psi_d - beta, (1 - f) I(q0) + f I(q1) between that ring's two nearest nodes (rr: d's
  // ring; f = 0, q0 = d on a one-node ring).  Indices and weight out, no reader passed
  // in: a lambda handed to a helper can put the kernel's whole functor on the stack
  KOKKOS_FORCEINLINE_FUNCTION
  static void Shift(const int d, const int rr, const Real beta, int &q0, int &q1,
                    Real &f) {
    const int o = Off(rr), nr = Off(rr + 1) - o;
    if (nr == 1) {q0 = q1 = d; f = 0.0; return;}
    const Real t = static_cast<Real>(d - o) - beta*nr/(2.0*M_PI);
    const Real tf = floor(t);
    f = t - tf;
    int k0 = static_cast<int>(tf) % nr;
    if (k0 < 0) {k0 += nr;}
    q0 = o + k0;
    q1 = o + ((k0 + 1 == nr) ? 0 : (k0 + 1));
  }
};

// a[r] of a 17-entry array at a run-time r by fixed indices (a run-time index into a
// functor's member array copies the whole functor to the stack)
template <class A>
KOKKOS_FORCEINLINE_FUNCTION
Real ScJlxPick17(const A &a, const int r) {
  Real v = a[0];
#pragma unroll
  for (int q = 1; q < 17; ++q) {v = (q == r) ? a[q] : v;}
  return v;
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_JLX_MAP_HPP_
