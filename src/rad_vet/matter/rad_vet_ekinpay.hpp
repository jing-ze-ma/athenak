#ifndef RAD_VET_MATTER_RAD_VET_EKINPAY_HPP_
#define RAD_VET_MATTER_RAD_VET_EKINPAY_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_ekinpay.hpp
//! \brief the floor-gas cap's momentum split (FloorCapMomentum) and floor_from_ekin's
//! payment of a gas raise from the kinetic energy (EkinFloorPay), shared by FloorGasCap
//! and the write-back's funding chain

#include <math.h>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/cell_locations.hpp"
#include "coordinates/gnomonic_raisevel.hpp"
#include "eos/general_c2p_hyd.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void FloorCapMomentum
//! \brief the floor-gas cap's msq = |m|^2 of a cell momentum p and, with lz, phi_hat f,
//! the part pf = m.phi_hat that carries L_z and the Cartesian arm R (else 0).
//! Cubed sphere: m2, m3 covariant on the unit tangents (cos_cell c), msq = m1^2 + (m2^2 -
//! 2 c m2 m3 + m3^2)/(1 - c^2), f covariant (0, f2, f3) (GnomonicPhiHat), pf = m_a phi^a;
//! spherical polar f = e3; Cartesian f = (-y, x)/R

KOKKOS_INLINE_FUNCTION
void FloorCapMomentum(const bool sph, const bool cub, const bool lz, const int pnl,
                      const RegionSize &sz, const Real c, const int ii, const int jj,
                      const int kk, const int nx1, const int nx2, const int nx3,
                      const Real p[3], Real f[3], Real &msq, Real &pf, Real &r) {
  const Real det = 1.0 - c*c;
  msq = cub ? p[0]*p[0] + (p[1]*p[1] - 2.0*c*p[1]*p[2] + p[2]*p[2])/det
            : p[0]*p[0] + p[1]*p[1] + p[2]*p[2];
  f[0] = f[1] = 0.0;
  f[2] = sph ? 1.0 : 0.0;
  pf = r = 0.0;
  if (!lz) return;
  if (cub) {
    GnomonicPhiHat(pnl, 0.25*M_PI*CellCenterX(jj, nx2, sz.x2min, sz.x2max),
                   0.25*M_PI*CellCenterX(kk, nx3, sz.x3min, sz.x3max), f[1], f[2]);
  } else if (!sph) {
    const Real cx = CellCenterX(ii, nx1, sz.x1min, sz.x1max);
    const Real cy = CellCenterX(jj, nx2, sz.x2min, sz.x2max);
    r = sqrt(cx*cx + cy*cy);
    if (r > 0.0) {
      f[0] = -cy/r;
      f[1] = cx/r;
    }
  }
  pf = cub ? (p[1]*(f[1] - c*f[2]) + p[2]*(f[2] - c*f[1]))/det
           : p[0]*f[0] + p[1]*f[1] + p[2]*f[2];
}

//----------------------------------------------------------------------------------------
//! \fn Real EkinFloorPay
//! \brief floor_from_ekin: up to un of a gas raise from the cell's kinetic energy at
//! fixed total energy, as the inversion pays its tfloor raise (EkinScale: the L_z part pf
//! phi_hat of FloorCapMomentum never scaled); p (density d) becomes the scaled momentum,
//! dp its change; returns what it paid

KOKKOS_INLINE_FUNCTION
Real EkinFloorPay(const bool sph, const bool cub, const int pnl, const RegionSize &sz,
                  const Real c, const int ii, const int jj, const int kk, const int nx1,
                  const int nx2, const int nx3, const Real d, const Real un, Real p[3],
                  Real dp[3]) {
  Real f[3], msq, pf, r, fs;
  FloorCapMomentum(sph, cub, true, pnl, sz, c, ii, jj, kk, nx1, nx2, nx3, p, f, msq, pf,
                   r);
  const Real ek = 0.5*msq/d, ekk = 0.5*pf*pf/d;
  const Real pay = fmin(un, fmax(ek - ekk, 0.0));
  dp[0] = dp[1] = dp[2] = 0.0;
  if (!(pay > 0.0)) return 0.0;
  EkinScale(ek, ekk, ek - pay, fs);
  for (int b = 0; b < 3; ++b) {
    const Real q = fs*(p[b] - pf*f[b]) + pf*f[b];
    dp[b] = q - p[b];
    p[b] = q;
  }
  return pay;
}

}  // namespace radvet
#endif  // RAD_VET_MATTER_RAD_VET_EKINPAY_HPP_
