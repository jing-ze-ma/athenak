#ifndef RAD_VET_CLOSURE_RAYS_RAY_SEGMENT_HPP_
#define RAD_VET_CLOSURE_RAYS_RAY_SEGMENT_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file ray_segment.hpp
//! \brief the weights of a segment whose source is linear in optical depth.

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <utility>

#include "athena.hpp"
#include "utils/launch_check.hpp"

// the positive first-order SC weights of one linear-in-tau sub-segment
KOKKOS_INLINE_FUNCTION
void VetSegW(const Real dtau, Real &ex, Real &w0, Real &wu) {
  ex = exp(-dtau);
  if (dtau < 1.0e-3) {
    w0 = dtau*(0.5 - dtau*(1.0/6.0 - dtau/24.0));
    wu = dtau*(0.5 - dtau*(1.0/3.0 - dtau/8.0));
  } else {
    const Real g = (1.0 - ex)/dtau;
    w0 = 1.0 - g;
    wu = g - ex;
  }
}

// v, or 0 where v < 0; a NaN stays (fmax(v, 0) makes it 0: a dark ray)
KOKKOS_INLINE_FUNCTION
Real RayPos(const Real v) {return (v <= 0.0) ? 0.0 : v;}

// fatal-error exit of the rays' setup: file, tag, msg
[[noreturn]] inline void RayFatalAt(const char *file, const char *tag,
                                   const std::string &msg) {
  (void) LaunchRefused("this stop");   // (then msg may only follow from it)
  std::cout << "### FATAL ERROR in " << file << std::endl << tag << msg << std::endl;
  std::exit(EXIT_FAILURE);   // (main's FatalExit)
}
[[noreturn]] inline void RayFatal(const std::string &msg) {
  RayFatalAt(__FILE__, "<rad_vet> rays: ", msg);
}


#endif  // RAD_VET_CLOSURE_RAYS_RAY_SEGMENT_HPP_
