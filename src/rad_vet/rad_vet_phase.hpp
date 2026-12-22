#ifndef RAD_VET_RAD_VET_PHASE_HPP_
#define RAD_VET_RAD_VET_PHASE_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_phase.hpp
//! \brief names a phase of the step for a profiler ("ph:..."); no fence, and nothing at
//! all without a Kokkos tool attached

#include <string>

#include "athena.hpp"

namespace radvet {

struct PhaseMark {
  explicit PhaseMark(const std::string &name) {Kokkos::Profiling::pushRegion(name);}
  ~PhaseMark() {Kokkos::Profiling::popRegion();}
  PhaseMark(const PhaseMark &) = delete;
  PhaseMark &operator=(const PhaseMark &) = delete;
};

}  // namespace radvet
#endif  // RAD_VET_RAD_VET_PHASE_HPP_
