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
//! construction (with Phi >= I_U/2 on the faces where S falls). chi, S are direction
//! d's: chi Gamma_d, S Gamma_d^-4 of a moving gas (FvsChiS, as the SC sweeps' ScGam).
//! A periodic seam's inflow is the image row's intensities of the last sweep (the
//! boundary-row store lg(slot, i, d), FvsSeamIn) in the sweep and RayFaceSums alike.

#include <math.h>

#include "athena.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"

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

// direction n's chi Gamma and S Gamma^-4 of cell (k, j, i) (mesh indices) from the
// band's ln chi, ln S (lc, ls)
template <typename V>
KOKKOS_INLINE_FUNCTION
void FvsChiS(const V &bv, const bool dop, const int m, const int k, const int j,
             const int i, const Real n[3], const Real lc, const Real ls, Real &chi,
             Real &s) {
  chi = exp(lc)*ScGam(bv, dop, m, k, j, i, n[0], n[1], n[2]);
  s = exp(ls)*ScGam4(bv, dop, m, k, j, i, n[0], n[1], n[2]);
}

// the inflow of direction d through a periodic seam: row slot s of lg through the
// trunk's wall map at the ghost (gk, gj) (band indices)
template <typename W, typename P, typename M3, typename W3, typename L>
KOKKOS_INLINE_FUNCTION
Real FvsSeamIn(const W &wl, const P &mp, const M3 &m3, const W3 &w3, const bool wint,
               const L &lg, const int m, const int gk, const int gj, const int s,
               const int i, const int d) {
  if (wl(m,gk,gj) == 0) return lg(s,i,d);
  if (!wint) return lg(s,i,mp(m,gk,gj,d));
  Real v = 0.0;
  for (int t = 0; t < 3; ++t) v += w3(m,gk,gj,d,t)*lg(s,i,m3(m,gk,gj,d,t));
  return v;
}

KOKKOS_INLINE_FUNCTION
Real FvsFace(const Real iu, const Real b, const Real ds) {
  return fmax(iu + b*ds, 0.5*iu);
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_FV_SPH_HPP_
