#ifndef RAD_VET_CLOSURE_RAYS_SC_FV_SPH_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_FV_SPH_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fv_sph.hpp
//! \brief <rad_vet>/ray_fv on sp: the face value of the FV-DO sweep (rays/sc_fv_sph.cpp)
//! and RayFaceSums, one rule so the faces are single valued. Deviation form
//!   Phi = max(I_U + b (S_D - S_U), I_U/2),  b = (1 - w)/2,  w = 1/(1 + t + t^2),
//! t = 5 min(chi_U, chi_D) dx (FVHOLO sweep3: thin faces upwind, thick faces centred S);
//! S_D > S_U: b (S_D - S_U) <= g_U/2, g_U = V chi S / (sum_f |A_f|/2) of the upwind
//! cell, so its outflow corrections take at most half its emission: I >= 0 by
//! construction (with Phi >= I_U/2 on the faces where S falls).

#include <math.h>

#include "athena.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"

namespace radvet {

// g of cell (m, k, j, i) with opacity chi and source S
KOKKOS_INLINE_FUNCTION
Real FvsBudget(const SolveArgs &x, const int m, const int k, const int j, const int i,
               const Real chi, const Real s) {
  const Real a = x.area[0](m,k,j,i) + x.area[0](m,k,j,i+1) + x.area[1](m,k,j,i) +
                 x.area[1](m,k,j+1,i) + x.area[2](m,k,j,i) + x.area[2](m,k+1,j,i);
  return 2.0*x.vol(m,k,j,i)*chi*s/a;
}

// b of a face (U upwind, D downwind; ds = S_D - S_U, gu = FvsBudget of U)
KOKKOS_INLINE_FUNCTION
Real FvsShare(const Real chiu, const Real chid, const Real dx, const Real ds,
              const Real gu) {
  const Real t = 5.0*fmin(chiu, chid)*dx, t2 = t + t*t;
  const Real b = 0.5*t2/(1.0 + t2);
  return (ds > 0.0) ? fmin(b, 0.5*gu/ds) : b;
}

KOKKOS_INLINE_FUNCTION
Real FvsFace(const Real iu, const Real b, const Real ds) {
  return fmax(iu + b*ds, 0.5*iu);
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_FV_SPH_HPP_
