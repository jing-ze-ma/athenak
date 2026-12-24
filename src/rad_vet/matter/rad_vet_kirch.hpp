#ifndef RAD_VET_MATTER_RAD_VET_KIRCH_HPP_
#define RAD_VET_MATTER_RAD_VET_KIRCH_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics & numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_kirch.hpp
//! \brief (TEST FZ_KD = 1) the optical depth between two cell centres where the opacity
//! changes with T on the way.  In a cooling front chi falls by 1000 within a part of one
//! cell; the cells' own chi times their half widths, t_a + t_b, is then the depth of the
//! hot side alone, up to 20 times too large.  A flux that is constant on the way gives
//! F tau = c/3 (E_a - E_b), tau = (E_a - E_b)/int dE/chi (Kirchhoff).  Each half cell
//! keeps its own gas (rho), chi follows T there as a power of E, the same one on both
//! sides, r = ln(kappa(T_a)/kappa(T_b)) at one rho, q = ln(E_a/E_b):
//!   tau = F1(q)/F1(q - r) (t_a e^-r + t_b),  F1(d) = (e^d - 1)/d.
//! r = 0 (kappa does not follow T, or equal T): t_a + t_b exactly, also at a step of rho.
//! The same number from either side.
//! rho of a half cell is constant only at a step of rho.  Where rho changes smoothly the
//! held rho leaves an error of second order in the change of ln chi over a cell (5e-4 in a
//! star's flux at 256 cells); there chi as a whole, rho kappa, is the power of E:
//! r = ln(chi_a/chi_b).  Between the two each cell gives phi, the share of the change of
//! ln rho around it that a limited slope carries (VetRhoShare: 1 smooth, 0 a step),
//!   r = ln(chi_a/chi_b) - (1 - phi) (1 + g) ln(rho_a/rho_b),  g = d ln kappa/d ln rho:
//! the form above with (1 - phi) (1 + g) - 1 for g, which is the number the cells keep

#include <cmath>

#include "athena.hpp"

namespace radvet {

KOKKOS_INLINE_FUNCTION
Real VetF1(const Real d) {
  return (fabs(d) < 1.0e-5) ? 1.0 + 0.5*d : expm1(d)/d;
}

//! \fn VetRhoShare
//! \brief one direction's part in phi: a, b the change of ln rho over the cell from its
//! lower and its upper neighbour (a wall on one side: the other's for both), n and w the
//! sums over the directions, phi = n/w (VetRhoSlope)
//! kph 1: 4ab/(a + b)^2, weight |a + b|; 2: phi = 1 (TEST); 3: 2ab/(a^2 + b^2), weight
//! a^2 + b^2: phi = 2 sum ab/sum (a^2 + b^2), the part of the change on one side of the
//! cell that goes on to the other side
KOKKOS_INLINE_FUNCTION
void VetRhoShare(const int kph, const Real a, const Real b, Real &n, Real &w) {
  if (kph == 3) {
    n += 2.0*a*b;
    w += a*a + b*b;
    return;
  }
  w += fabs(a + b);
  if (kph == 2) {
    n += fabs(a + b);
  } else if (a*b > 0.0) {
    n += 4.0*a*b/fabs(a + b);
  }
}

//! \fn VetRhoSlope
//! \brief the slope number a cell keeps for VetKirch: (1 - phi) (1 + g) - 1
KOKKOS_INLINE_FUNCTION
Real VetRhoSlope(const Real g, const Real n, const Real w) {
  const Real phi = (w > 0.0) ? fmax(fmin(n/w, 1.0), 0.0) : 1.0;
  return (1.0 - phi)*(1.0 + g) - 1.0;
}

//! \fn VetKirch
//! \brief tau/(t_a + t_b); per cell: lx ln chi, ls ln E (its a T^4 or S), lk ln
//! kappa (per gram, of the gas at rest, so that lx - lk is ln rho, in the rays' frame of
//! moving gas its ln Gamma too), g VetRhoSlope of d ln kappa/d ln rho at its T
KOKKOS_INLINE_FUNCTION
Real VetKirch(const Real lxa, const Real lsa, const Real lka, const Real ga,
              const Real lxb, const Real lsb, const Real lkb, const Real gb,
              const Real ta, const Real tb) {
  const Real r = lka - lkb + 0.5*(ga + gb)*((lxb - lkb) - (lxa - lka));
  const Real q = lsa - lsb;
  if (r == 0.0 || !(ta + tb > 0.0)) {return 1.0;}
  const Real f = VetF1(q)/VetF1(q - r)*(ta*exp(-r) + tb)/(ta + tb);
  return (Kokkos::isfinite(f) && f > 0.0) ? f : 1.0;
}

//! \fn VetFollow
//! \brief (TEST TRK_TH = 1) q -> ln E_a/E_b of the light, and the share of r = ln kappa_a/
//! kappa_b that T has on the light's way.  VetKirch lets chi follow T between the centres
//! because there T follows the light (F constant, a T^4 = E).  Where a T^4 changes by e^qt
//! and E by e^q only, the light explains the share q/qt of the change of T (0 .. 1); the
//! rest is no profile the light sees: each half keeps its own chi.  Opaque gas has E = a T^4:
//! 1, VetKirch as before; transparent gas, whose T owes nothing to the light: t_a + t_b
KOKKOS_INLINE_FUNCTION
Real VetFollow(const Real q, const Real qt) {
  return (qt == 0.0) ? 1.0 : fmax(fmin(q/qt, 1.0), 0.0);
}

//! \fn VetKirchL
//! \brief VetKirch with the light's ln E (le) and the gas's 4 ln T (ls)
KOKKOS_INLINE_FUNCTION
Real VetKirchL(const Real lxa, const Real lsa, const Real lea, const Real lka, const Real ga,
               const Real lxb, const Real lsb, const Real leb, const Real lkb, const Real gb,
               const Real ta, const Real tb) {
  const Real q = lea - leb;
  const Real r = VetFollow(q, lsa - lsb)*
                 (lka - lkb + 0.5*(ga + gb)*((lxb - lkb) - (lxa - lka)));
  if (r == 0.0 || !(ta + tb > 0.0)) {return 1.0;}
  const Real f = VetF1(q)/VetF1(q - r)*(ta*exp(-r) + tb)/(ta + tb);
  return (Kokkos::isfinite(f) && f > 0.0) ? f : 1.0;
}

//! \fn VetKirchE
//! \brief VetKirch where e^q = E_a/E_b is at hand: one exponential, e^-r.  F1 from its
//! exponential; below |d| = 0.01, where e^d - 1 cancels, its series (the next term is
//! d^6/5040, below round-off)
KOKKOS_INLINE_FUNCTION
Real VetF1E(const Real d, const Real ed) {
  return (fabs(d) < 1.0e-2) ?
         1.0 + d*(1.0/2.0 + d*(1.0/6.0 + d*(1.0/24.0 + d*(1.0/120.0 + d/720.0)))) :
         (ed - 1.0)/d;
}

KOKKOS_INLINE_FUNCTION
Real VetKirchE(const Real lxa, const Real lsa, const Real lka, const Real ga,
               const Real lxb, const Real lsb, const Real lkb, const Real gb,
               const Real ta, const Real tb, const Real eq) {
  const Real r = lka - lkb + 0.5*(ga + gb)*((lxb - lkb) - (lxa - lka));
  const Real q = lsa - lsb;
  if (r == 0.0 || !(ta + tb > 0.0)) {return 1.0;}
  const Real x = exp(-r);
  const Real f = VetF1E(q, eq)/VetF1E(q - r, eq*x)*(ta*x + tb)/(ta + tb);
  return (Kokkos::isfinite(f) && f > 0.0) ? f : 1.0;
}

}  // namespace radvet
#endif  // RAD_VET_MATTER_RAD_VET_KIRCH_HPP_
