//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_cart.cpp
//! \brief ray_lc's walk and tallies on a Cartesian mesh

#include "rad_vet/closure/rays/lc_book.hpp"
#include "rad_vet/closure/rays/lc_walk.hpp"

namespace radvet {
template void RadiationVet::LcWalkAs<LC_CART>(LcData &, const bool, const bool,
                                              const int, const bool);
template void RadiationVet::LcAim<LC_CART>(LcData &, const int, const int);
template void RadiationVet::LcBook<LC_CART>(LcData &, const int, const Real, const int,
                                            const bool);
}  // namespace radvet
