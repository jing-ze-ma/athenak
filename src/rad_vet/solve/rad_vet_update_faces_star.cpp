//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_update_faces_star.cpp
//! \brief the write-back's cross fluxes (WbCrossFaces) on the stars' meshes

#include "rad_vet/solve/rad_vet_update_faces.hpp"

namespace radvet {
// (the stars' two cases)
#define VET_WB_CROSS(n, C) template void WbCrossFaces<n>( \
    decltype(C::As<2, true>(nullptr)), decltype(C::As<2>(nullptr)), \
    const DvceArray5D<Real> &, const FaceGrid &)
VET_WB_CROSS(0, StarCase<false>);
VET_WB_CROSS(1, StarCase<false>);
VET_WB_CROSS(2, StarCase<false>);
VET_WB_CROSS(0, StarCase<true>);
VET_WB_CROSS(1, StarCase<true>);
VET_WB_CROSS(2, StarCase<true>);
#undef VET_WB_CROSS

}  // namespace radvet
