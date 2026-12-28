#ifndef RAD_VET_MATTER_RAD_VET_KIRCH_HPP_
#define RAD_VET_MATTER_RAD_VET_KIRCH_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics & numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_kirch.hpp
//! \brief the optical depth between two cell centres where the opacity
//! changes with T on the way.  In a cooling front chi falls by 1000 within a part of one
//! cell; the cells' own chi times their half widths, t_a + t_b, is then the depth of the
//! hot side alone, up to 20 times too large.  A flux that is constant on the way gives
//! F tau = c/3 (E_a - E_b), tau = (E_a - E_b)/int dE/chi (Kirchhoff).  Each half cell
//! keeps its own gas (rho), chi follows T there as a power of E, the same one on both
//! sides, r = ln(kappa(T_a)/kappa(T_b)) at one rho, q = ln(E_a/E_b):
//!   tau = F1(q)/F1(q - r) (t_a e^-r + t_b),  F1(d) = (e^d - 1)/d.
//! r = 0 (kappa does not follow T, or equal T): t_a + t_b exactly, also at a step of rho.
//! The same number from either side.
//! k the opacity a gram that the cells' own depths were made with: ln(k_a/k_b) is what T
//! and rho do together.  Rho's part goes off by the opacity's values, no derivative of
//! it: the two cells' states and the two crossed ones, the mean of what rho does at the
//! one T and at the other,
//!   r = ln(k_a/k_b) - [ln k(rho_a, T_a) - ln k(rho_b, T_a)
//!                      + ln k(rho_a, T_b) - ln k(rho_b, T_b)]/2.
//! (Inside a solve the lines' chi is a pass older than their T, or held, and T jumps by
//! its half in a front: r from the opacity at the new T alone put t_a e^-r off by kappa's
//! change from pass to pass, up to 8 times.  Where chi is of T, r is what T does at one
//! rho.) rho of a half cell is constant only at a step of rho.  Where rho changes
//! smoothly the held rho leaves an error of second order in the change of ln chi over a
//! cell (5e-4 in a star's flux at 256 cells)

#include <cmath>

#include "athena.hpp"

namespace radvet {

KOKKOS_INLINE_FUNCTION
Real VetF1(const Real d) {
  return (fabs(d) < 1.0e-5) ? 1.0 + 0.5*d : expm1(d)/d;
}

//! \struct VetKirchCell
//! \brief what the depth asks of a cell: ln rho (of the gas at rest), 4 ln T, ln of the
//! opacity a gram in use and at (rho, T)
struct VetKirchCell {Real d, s, k, o;};

//! \fn VetKirch
//! \brief tau/(t_a + t_b) between the centres of a and b, ta, tb their chi times the way
//! to the face; kap(ln rho, 4 ln T) ln of the opacity a gram (VetKapLaw)
template <class KapT>
KOKKOS_INLINE_FUNCTION Real VetKirch(const KapT &kap, const VetKirchCell &a,
                                     const VetKirchCell &b, const Real ta,
                                     const Real tb) {
  Real r = a.k - b.k;
  if (a.d != b.d) {r -= 0.5*((a.o - kap(b.d, a.s)) + (kap(a.d, b.s) - b.o));}
  if (r == 0.0 || !(ta + tb > 0.0)) {return 1.0;}
  const Real q = a.s - b.s;
  const Real f = VetF1(q)/VetF1(q - r)*(ta*exp(-r) + tb)/(ta + tb);
  return (Kokkos::isfinite(f) && f > 0.0) ? f : 1.0;
}

}  // namespace radvet
#endif  // RAD_VET_MATTER_RAD_VET_KIRCH_HPP_
