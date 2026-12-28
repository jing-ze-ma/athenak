//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_update_faces_any.cpp
//! \brief the write-back's cross fluxes (WbCrossFaces) on any mesh

#include "rad_vet/solve/rad_vet_update_faces.hpp"

namespace radvet {
// (any mesh)
#define VET_WB_CROSS(n, C) template void WbCrossFaces<n>( \
    decltype(C::As<2, true>(nullptr)), decltype(C::As<2>(nullptr)), \
    const DvceArray5D<Real> &, const FaceGrid &)
VET_WB_CROSS(0, AnyCase);
VET_WB_CROSS(1, AnyCase);
VET_WB_CROSS(2, AnyCase);
#undef VET_WB_CROSS

}  // namespace radvet
