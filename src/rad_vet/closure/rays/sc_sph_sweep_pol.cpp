//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_sph_sweep_pol.cpp
//! \brief <rad_vet>/vet_gd: ray_jiang_lean on the full sphere (poles): the spherical-polar
//! shell sweep (sc_sph_sweep_shell.inc, SLAB 0) with VET_VGD_SWEEP_POL 1, whose general
//! kernel takes ScJlx::MixP / At<LB, true> (the axis rows' mu and psi parts capped apart);
//! its own instance so the wedge's kernels (ScSweepSp) hold none of it.
//!
//!  called from: rays/sc_sph_sweep.cpp

#include <math.h>

#include <algorithm>
#include <array>
#include <type_traits>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_cs.hpp"
#include "rad_vet/closure/rays/sc_jlx.hpp"
#include "rad_vet/closure/rays/sc_jlx_halo.hpp"
#include "rad_vet/closure/rays/sc_jlx_kern.hpp"
#include "rad_vet/closure/rays/sc_jlx_mu.hpp"

namespace radvet {

#define VET_VGD_SWEEP_NAME ScSweepPol
#define VET_VGD_SWEEP_SLAB 0
#define VET_VGD_SWEEP_POL 1
#include "rad_vet/closure/rays/sc_sph_sweep_shell.inc"
#undef VET_VGD_SWEEP_NAME
#undef VET_VGD_SWEEP_SLAB
#undef VET_VGD_SWEEP_POL

}  // namespace radvet
