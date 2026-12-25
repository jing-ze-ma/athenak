//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk_cart.cpp
//! \brief ray_trk's walk and tallies on a Cartesian mesh

#include "rad_vet/closure/rays/sc_trk_walk.hpp"

namespace radvet {
template void RadiationVet::TrkWalkAs<TRK_CART>(TrkData &, const bool, const bool, const int,
                                              const bool);
template void RadiationVet::TrkAim<TRK_CART>(TrkData &, const int, const int);
template void RadiationVet::TrkBook<TRK_CART>(TrkData &, const int, const Real, const int,
                                            const bool);
}  // namespace radvet
