//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_sph_sweep.cpp
//! \brief <rad_vet>/vet_gd: the Eddington tensor on the spherical-polar grid from a
//! short-characteristics formal solution along globally fixed (Cartesian) directions.
//!
//! The grey equation n . grad I = chi (S - I) is swept shell by shell for a fixed set of
//! straight-ray directions (HEALPix or product set; weights integrate 1, n, nn exactly).
//! Two passes, one launch per shell, one thread per (block, cell, direction):
//!   inward (n . r_hat < 0), top-down: upwind point on shell i+1 (vacuum at the top);
//!   outward (n . r_hat >= 0), bottom-up: shell i-1, or beyond the tangent point on the
//!     same shell (inward value), or the inner face (diffusion intensity).
//! Upwind I, ln chi, ln S are bilinear in (theta, phi) index space; S is linear in tau.
//! Periodic theta/phi walls: ghost intensities are re-indexed by the local-frame map
//! n -> M n (nearest set direction). Block boundaries: exact per shell (the inflow of
//! this sweep); only a reflecting outer x1 face reads the previous build.
//! Output: the intensities vgd_i (ClosureFromSc, RayFaceSums).
//!
//!  called from: rays/sc_build.cpp
//!  calls into: rad_vet_params_closure.cpp, rays/sc_bandring.cpp, rays/sc_cart_setup.cpp,
//!    rays/sc_cs_sweep.cpp, rays/sc_setup.cpp, rays/sc_sph_globalband.cpp,
//!    rays/sc_sph_halo.cpp, rays/sc_sph_halo_exact.cpp,
//!    rays/sc_sph_walls.cpp, rays/sc_tables.cpp

#include <math.h>

#include <algorithm>
#include <array>
#include <type_traits>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <limits>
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

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSweep
//! \brief one sweep (inward then outward) of every direction

void RadiationVet::ScSweep() {
  // (the intensities lie under the mem_arena's binds, MemArenaBind)
  if (marena_k2live) ScFatal("a sweep while the mem_arena holds this step's K2");
  if (vgd_fvc) {   // ray_fvc (rays/sc_fvc_cart.cpp)
    if (vgd_trk) {TrkPass();} else {ScFvcPass();}   // (ray_trk: rays/sc_trk.cpp)
    if (fvc_wire) {   // (dbg_fvc_wire: rays/sc_fvc_wire.cpp)
      if (vgd_trk) {   // (the per-direction light too: the lines make none)
        Kokkos::deep_copy(vgd_i.d, std::numeric_limits<Real>::quiet_NaN());
      }
      FvcWirePoisonBuild();
      FvcWireBooks(fvc_wbk);
      ++fvc_wnb;
    }
    return;
  }
  if (vgd_csg) {   // the cubed sphere (rays/sc_cs_sweep.cpp; ray_local: sc_loc_cs.cpp)
    if (vgd_loc) {
      ScCsSweepLoc();
    } else {
      ScCsSweep();
    }
    return;
  }
  if (vgd_slab == 1) {
    if (cln_book) {
      ScBookSweep();
      return;
    }
    ScSweepSlab();
    return;
  }
  // (ray_jiang_lean, vgd_jlx: today's ScSweepSp below, rays/sc_jlx.hpp)
  if (vgd_loc) {   // ray_local (rays/sc_loc_sweep.cpp)
    ScSweepLoc();
    return;
  }
  // (ray_jiang_lean on the full sphere: its own instance, MixP; the wedge's kernels hold
  // none of it)
  if (vgd_jlx && vgd_pol) {
    ScSweepPol();
    return;
  }
  ScSweepSp();
}

// one shell sweep per translation unit (they compile in parallel):
// ScSweepSlab in sc_sph_sweep_slab.cpp
#define VET_VGD_SWEEP_NAME ScSweepSp
#define VET_VGD_SWEEP_SLAB 0
#include "rad_vet/closure/rays/sc_sph_sweep_shell.inc"
#undef VET_VGD_SWEEP_NAME
#undef VET_VGD_SWEEP_SLAB

}  // namespace radvet
