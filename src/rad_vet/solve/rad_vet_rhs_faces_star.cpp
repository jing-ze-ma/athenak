//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_rhs_faces_star.cpp
//! \brief the right-hand side's faces (RhsFacesDir, RhsFacesEnd) on the stars' meshes

#include "rad_vet/solve/rad_vet_rhs_faces.hpp"

namespace radvet {
// (the stars' two cases)
#define VET_RHS_FACES(n, C) \
  template void RhsFacesDir<n>(decltype(C::As<0, true>(nullptr)), \
                               decltype(C::As<2, true>(nullptr)), const FaceGrid &); \
  template void RhsFacesEnd<n>(decltype(C::As(nullptr)), decltype(C::As<2>(nullptr)), \
                               const FaceGrid &)
VET_RHS_FACES(0, StarCase<false>);
VET_RHS_FACES(1, StarCase<false>);
VET_RHS_FACES(2, StarCase<false>);
VET_RHS_FACES(0, StarCase<true>);
VET_RHS_FACES(1, StarCase<true>);
VET_RHS_FACES(2, StarCase<true>);
#undef VET_RHS_FACES

}  // namespace radvet
