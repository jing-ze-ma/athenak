#ifndef HYDRO_FACE_DENSITY_HPP_
#define HYDRO_FACE_DENSITY_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file face_density.hpp
//! \brief <rad_vet>/advect_face = hydro: the density rho_f of each face (Hydro::rhof,
//! MHD::rhof) for which F_rho/rho_f is the velocity of the Riemann solver's flux

#include <limits>

#include "athena.hpp"

namespace hydro {
//----------------------------------------------------------------------------------------
//! \fn void DonorDensity
//! \brief the density of the reconstructed state the mass flux flx comes from, at the
//! faces i = il..iu of direction d (Hydro::rhof)

KOKKOS_INLINE_FUNCTION
void DonorDensity(TeamMember_t const &member, const int d, const int m, const int k,
                  const int j, const int il, const int iu, const ScrArray2D<Real> &wl,
                  const ScrArray2D<Real> &wr, const DvceArray5D<Real> &flx,
                  const DvceArray5D<Real> &rhof) {
  par_for_inner(member, il, iu, [&](const int i) {
    rhof(m,d,k,j,i) = (flx(m,IDN,k,j,i) >= 0.0) ? wl(IDN,i) : wr(IDN,i);
  });
  member.team_barrier();   // (the next row's reconstruction rewrites wl, wr)
}

//----------------------------------------------------------------------------------------
//! \fn Real HllDensity
//! \brief rho_f of an HLL mass flux f, which also moves a density jump: v is the velocity
//! (S_R v_L - S_L v_R)/(S_R - S_L) it gives a density without one (LLF: (v_L + v_R)/2).
//! 0 (the two cells' mean, v to O(dx^2)) where the jump cancels f: there a round-off
//! change of f after the solver would give any velocity

KOKKOS_INLINE_FUNCTION
Real HllDensity(const Real f, const Real v, const Real rl, const Real rr) {
  if (fabs(f) <= 1.0e-8*fmax(rl, rr)*fabs(v)) return 0.0;
  return (v != 0.0) ? f/v : std::numeric_limits<Real>::max();
}
} // namespace hydro
#endif // HYDRO_FACE_DENSITY_HPP_
