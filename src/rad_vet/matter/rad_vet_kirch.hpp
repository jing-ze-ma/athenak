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
//! k the opacity a gram that the cells' own depths were made with: ln(k_a/k_b) is what T and rho
//! do together.  Rho's part goes off by the opacity's values, no derivative of it: the two
//! cells' states and the two crossed ones, the mean of what rho does at the one T and at the
//! other,
//!   r = ln(k_a/k_b) - [ln k(rho_a, T_a) - ln k(rho_b, T_a)
//!                      + ln k(rho_a, T_b) - ln k(rho_b, T_b)]/2.
//! (Inside a solve the lines' chi is a pass older than their T, or held, and T jumps by its
//! half in a front: r from the opacity at the new T alone put t_a e^-r off by kappa's change
//! from pass to pass, up to 8 times.  Where chi is of T, r is what T does at one rho.)
//! rho (and rho's part of kappa) does not follow E but the way: dE/k_T(E) = -F rho k_rho dx.
//! In each half cell it is exponential, by the share p of the change to the neighbour's centre
//! that a limited slope carries there (VetRhoPart: 1 smooth, 0 at a step, where rho is held),
//! X = ln(rho_a/rho_b) + rho's part of ln(k_a/k_b), w the half cells' shares of the way:
//!   t_a -> t_a F1(-p_a X w_a), t_b -> t_b F1(p_b X w_b)
//! Exact for an isothermal atmosphere; in a star's envelope (rho z^3.25, Kramers) the error is
//! -.54 (dx/z)^2, of held rho 2.97.  (chi as a whole a power of E, r = ln(chi_a/chi_b), is
//! exact in the envelope, but half the depth where rho falls by 20 a cell at one T)

#include <cmath>

#include "athena.hpp"

namespace radvet {

KOKKOS_INLINE_FUNCTION
Real VetF1(const Real d) {
  return (fabs(d) < 1.0e-5) ? 1.0 + 0.5*d : expm1(d)/d;
}

//! \struct VetKirchCell
//! \brief what the depth asks of a cell: ln rho (of the gas at rest), 4 ln T, ln of the opacity a
//! gram in use and at (rho, T)
//! p the share of rho's slope (0: rho held)
struct VetKirchCell {Real d, s, k, o, p = 0.0;};

//! \fn VetRhoPart
//! \brief p of a cell along one axis: a, b the slopes of ln rho to its two neighbours (at a wall
//! twice the other one's): the van Leer slope over the plain mean, 1 - O(dx^2) in smooth gas,
//! 0 at an extremum; at a step it leaves the cell the slope of its smooth side, twice
KOKKOS_INLINE_FUNCTION
Real VetRhoPart(const Real a, const Real b) {
  return (a*b > 0.0) ? 4.0*(a/(a + b))*(b/(a + b)) : 0.0;
}

//! \fn VetKirch
//! \brief tau/(t_a + t_b) between the centres of a and b, ta, tb their chi times the way to
//! the face; kap(ln rho, 4 ln T) ln of the opacity a gram (VetKapLaw)
template <class KapT>
KOKKOS_INLINE_FUNCTION
Real VetKirch(const KapT &kap, const VetKirchCell &a, const VetKirchCell &b, const Real ta,
              const Real tb) {
  Real r = a.k - b.k, x = a.d - b.d, ga = 1.0, gb = 1.0;
  if (x != 0.0) {
    const Real rk = 0.5*((a.o - kap(b.d, a.s)) + (kap(a.d, b.s) - b.o));
    r -= rk;
    x += rk;
    if ((a.p > 0.0 || b.p > 0.0) && ta > 0.0 && tb > 0.0) {   // (w: of the opacity in ta, tb)
      const Real w = 1.0/(1.0 + tb/ta*exp((a.k + a.d) - (b.k + b.d)));
      ga = VetF1(-a.p*x*w);
      gb = VetF1(b.p*x*(1.0 - w));
    }
  }
  if ((r == 0.0 && ga == 1.0 && gb == 1.0) || !(ta + tb > 0.0)) {return 1.0;}
  const Real q = a.s - b.s;
  const Real f = VetF1(q)/VetF1(q - r)*(ta*exp(-r)*ga + tb*gb)/(ta + tb);
  return (Kokkos::isfinite(f) && f > 0.0) ? f : 1.0;
}

}  // namespace radvet
#endif  // RAD_VET_MATTER_RAD_VET_KIRCH_HPP_
