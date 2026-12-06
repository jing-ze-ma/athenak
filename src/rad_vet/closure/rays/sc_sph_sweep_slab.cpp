//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_sph_sweep_slab.cpp
//! \brief <rad_vet>/vet_gd: the Cartesian-slab shell sweep (sc_sph_sweep_shell.inc,
//! SLAB 1); its own translation unit so the sweeps of sc_sph_sweep.cpp compile in
//! parallel.
//!
//!  called from: rays/sc_sph_sweep.cpp

#include <math.h>

#include <algorithm>
#include <array>
#include <type_traits>
#include <vector>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_cs.hpp"
#include "rad_vet/closure/rays/sc_csc.hpp"
#include "rad_vet/closure/rays/sc_sph_facesum.hpp"

namespace radvet {

#define VET_VGD_SWEEP_FS 0
#define VET_VGD_SWEEP_NAME ScSweepSlab
#define VET_VGD_SWEEP_SLAB 1
#include "rad_vet/closure/rays/sc_sph_sweep_shell.inc"
#undef VET_VGD_SWEEP_NAME
#undef VET_VGD_SWEEP_SLAB
#undef VET_VGD_SWEEP_FS

}  // namespace radvet
