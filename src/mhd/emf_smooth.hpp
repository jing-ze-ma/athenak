#ifndef MHD_EMF_SMOOTH_HPP_
#define MHD_EMF_SMOOTH_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file emf_smooth.hpp
//! \brief the GS07 upwind weight (EmfSmoothW), shared by MHD::CornerE and the cube-vertex
//! EMF of MHD::CsVertexEmf3.

#include <limits>
#include "athena.hpp"

namespace mhd {
//----------------------------------------------------------------------------------------
//! \fn Real EmfSmoothW(fd, eps, rhoe)
//! \brief Weight of the LEFT (lower-index) upwind choice in the GS07 corner EMF.
//! Default (eps < 0): the GS07 switch, the upwind side, and the mean of both where the
//! mass flux is zero, i.e. below 1024 rounding errors of rho c, 2e-13 (there its sign is
//! an accident of the rounding: a flow and its mirror image took different sides.  HLLD at
//! a panel seam rounds to 13, a flow that slow moves nothing).
//! <mhd>/emf_smooth = eps: a smooth function of the face mass flux fd,
//!   w = 0.5*(1 + fd/sqrt(fd^2 + delta^2)),  delta = eps*sqrt(rho*e)  (~ eps*rho*c_s),
//! instead of the step function w = (fd >= 0).  The step makes the semi-discrete
//! right-hand side DISCONTINUOUS wherever a face mass flux changes sign (any flow at
//! rest or turning, and every low-Mach flow, where fd is round-off-sized noise about 0):
//! the two upwind choices differ by O(dx^2 d^2E/dx^2), so a Runge-Kutta stage that lands
//! on the other side of the switch than its predecessor costs an O(dt * jump) local
//! error, and the global temporal error is FIRST order at fixed grid (in-plane-B
//! magnetized Gresho vortex, M = 0.01: B order 0.8-1.3, v 1.2).  eps = 0 is the GS07
//! rule for a zero mass flux (the average of both sides) applied to every face.
//! For |fd| >> delta the weight is 1 or 0 to O(delta^2/fd^2): GS07 is recovered in any
//! flow that is not slow compared with eps*c_s.

KOKKOS_INLINE_FUNCTION
Real EmfSmoothW(const Real fd, const Real eps, const Real rhoe) {
  if (eps < 0.0) {
    // counted, not fitted: ~100 roundings (slopes and frames of two states 32, pressures
    // 52, S_M and rho* 16) of <= rho (c_f + |v|), ~10 rho c in a fast or magnetized gas
    constexpr Real r = 1024.0*std::numeric_limits<Real>::epsilon();
    return (fd*fd <= r*r*rhoe) ? 0.5 : ((fd > 0.0) ? 1.0 : 0.0);
  }
  const Real del2 = eps*eps*rhoe;
  if (del2 <= 0.0) {   // eps = 0: GS07 zero-mass-flux rule everywhere
    return 0.5;
  }
  return 0.5*(1.0 + fd/sqrt(fd*fd + del2));
}

//----------------------------------------------------------------------------------------
//! \fn Real EmfPick(fd, eps, ra, rb, a, b)
//! \brief the GS07 upwind choice: a for fd > 0 (its reference EMF in cell A), b for
//! fd < 0 (cell B); ra, rb = rho*e (rho*c_iso^2 isothermal) of those cells.

KOKKOS_INLINE_FUNCTION
Real EmfPick(const Real fd, const Real eps, const Real ra, const Real rb,
             const Real a, const Real b) {
  const Real w = EmfSmoothW(fd, eps, 0.5*(ra + rb));
  if (eps < 0.0 && w != 0.5) return (w > 0.5) ? a : b;
  return b + w*(a - b);
}
}  // namespace mhd
#endif  // MHD_EMF_SMOOTH_HPP_
