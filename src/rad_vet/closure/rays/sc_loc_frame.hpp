#ifndef RAD_VET_CLOSURE_RAYS_SC_LOC_FRAME_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_LOC_FRAME_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_loc_frame.hpp
//! \brief ray_local's frames, shared by every geometry: a frame is three Cartesian rows
//! (e_r, e_1, e_2), right-handed; a direction's local components are (n.e_r, n.e_1,
//! n.e_2) and its ring angles alpha = acos(n.e_r), psi = atan2(n.e_2, n.e_1)
//! (rays/sc_local.hpp's grid).
//!  - spherical polar: (e_r, e_theta, e_phi) (LocalBasis);
//!  - cubed sphere: on panel p (axes a, b, n, coordinates/cubed_sphere.hpp) at the unit
//!    vector r: e_r = r, e_1 = the panel's b orthonormalised against r (the chart's
//!    d/deta direction), e_2 = e_r x e_1.  (USER 12-20: oriented as sp's (e_r, e_theta,
//!    e_phi): on the equatorial panels b = z, so e_1 = -e_theta and the 126 set's rings
//!    sit as on sp (the set is symmetric under psi -> psi + pi); the earlier e_1 = a
//!    turned the rings by 90 deg and darkened shadows, exact discrete-ordinate shade
//!    0.85 / 0.106 vs sp 1.61 / 1.11.)  It is defined beyond the panel's edge too (the
//!    gnomonic chart is), so a cell of panel q read at a foot on panel p is read in q's
//!    frame at the foot: the seam's turn of the light is part of the angle read;
//!  - Cartesian: the global frame (no turn: today's slab sweep, vgd_locf = 3).

#include <math.h>

#include "athena.hpp"
#include "coordinates/cubed_sphere.hpp"

namespace radvet {

// the frame of cubed-sphere panel p at the unit vector r: rows e_r, e_1 (along b), e_r x e_1
KOKKOS_INLINE_FUNCTION
void ScLocCsFrame(const int p, const Real r[3], Real e[3][3]) {
  if (p < 0) {   // (ray_local_frame = global: the global frame)
    for (int u = 0; u < 3; ++u) {
      for (int c = 0; c < 3; ++c) {e[u][c] = (u == c) ? 1.0 : 0.0;}
    }
    return;
  }
  Real a[3], b[3], nn[3];
  cubed_sphere::PanelFrame(p, a, b, nn);
  (void) a;
  (void) nn;
  // (e_1 along the panel's b tangent: the frame oriented as sp's, see the file note)
  const Real br = b[0]*r[0] + b[1]*r[1] + b[2]*r[2];
  Real t[3];
  for (int c = 0; c < 3; ++c) {t[c] = b[c] - br*r[c];}
  const Real it = 1.0/sqrt(t[0]*t[0] + t[1]*t[1] + t[2]*t[2]);
  for (int c = 0; c < 3; ++c) {
    e[0][c] = r[c];
    e[1][c] = t[c]*it;
  }
  e[2][0] = r[1]*e[1][2] - r[2]*e[1][1];
  e[2][1] = r[2]*e[1][0] - r[0]*e[1][2];
  e[2][2] = r[0]*e[1][1] - r[1]*e[1][0];
}

// a direction's Cartesian components from its local ones l in frame e
KOKKOS_INLINE_FUNCTION
void ScLocToCart(const Real l0, const Real l1, const Real l2, const Real e[3][3],
                 Real n[3]) {
  for (int c = 0; c < 3; ++c) {n[c] = l0*e[0][c] + l1*e[1][c] + l2*e[2][c];}
}

// the ring angles (alpha, psi) of the Cartesian direction n in frame e (the turn of a
// line between two frames: its n in the arriving cell's frame, then this at the foot)
KOKKOS_INLINE_FUNCTION
void ScLocTurn(const Real n[3], const Real e[3][3], Real &al, Real &ps) {
  const Real mr = n[0]*e[0][0] + n[1]*e[0][1] + n[2]*e[0][2];
  const Real m1 = n[0]*e[1][0] + n[1]*e[1][1] + n[2]*e[1][2];
  const Real m2 = n[0]*e[2][0] + n[1]*e[2][1] + n[2]*e[2][2];
  al = atan2(sqrt(m1*m1 + m2*m2), mr);
  ps = atan2(m2, m1);
}

// the frame of cubed-sphere band position (m, kb, jb): its unit vector cr, its owner's
// panel lp (RadiationVet::vgd_csr, vgd_lcp)
template <class CR, class LP>
KOKKOS_INLINE_FUNCTION
void ScLocCsCell(const CR &cr, const LP &lp, const int m, const int kb, const int jb,
                 Real e[3][3]) {
  const Real rh[3] = {cr(m,kb,jb,0), cr(m,kb,jb,1), cr(m,kb,jb,2)};
  ScLocCsFrame(lp(m,kb,jb), rh, e);
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_LOC_FRAME_HPP_
