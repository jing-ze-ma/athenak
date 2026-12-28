//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file ray_build.cpp
//! \brief one build of the rays: the source, the light along the lines, the checks.
//!
//!  called from: rad_vet_closure_trace.cpp (RayCompute)
//!  calls into: rad_vet_closure_trace.cpp (RaysBad), rays/lc_lag.cpp (LcTdInit),
//!  rays/lc_pass.cpp (LcPass), rays/ray_source.cpp (VetRaySource) and others

#include <cstdio>
#include <iostream>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/ray_segment.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RaySource
//! \brief ln chi, ln S of every cell (VetRaySource), in the arena's part for a build

void RadiationVet::RaySource() {
  MemArenaTail();
  VetRaySource();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayCompute
//! \brief the source, the light along the lines and its moments; each part timed (fenced)

void RadiationVet::RayCompute() {
  Kokkos::Timer tm;
  RaySource();
  Kokkos::fence();
  vgd_tsrc += tm.seconds();
  // (the lines' arrays, new lines' too, lie over the closure in the mem_arena.  A build
  // that makes no moments leaves the ones that are there: vgd_tdnm, the hydro reads D
  // until the next stage's; vgd_tdnl, a start's steady light, the next build's source
  // reads D)
  const bool make = !vgd_tds.is_allocated();
  HostArray5D<Real> old;
  if (MemArenaIn(cln_s.data()) &&
      (vgd_tdnm || make || (vgd_tdf && vgd_tdq > 0.0 && lc_old != 0))) {
    old = Kokkos::create_mirror(HostMemSpace(), cln_s);
    Kokkos::deep_copy(old, cln_s);
  }
  if (make) {LcTdInit();}
  // a time step without a stored light (a restart file without one, or of other lines):
  // its old light is the steady light of the present state, made first (TraceRays)
  if (vgd_tdf && vgd_tdq > 0.0 && lc_old != 0) {
    vgd_tdnl = true;
    vgd_tdnq = vgd_tdq;
    vgd_tdn1 = vgd_tds1;
    vgd_tdq = 0.0;
    vgd_tds1 = false;
    RaySource();   // (as I^0's: from the state alone)
    if (global_variable::my_rank == 0) {
      std::printf(
          "<rad_vet> NOTE cycle %d: no stored light at this step's start, it starts "
          "from the steady light of the present state\n",
          pmy_pack->pmesh->ncycle);
    }
  }
  tm.reset();
  // (the lines' scratch lies under the mem_arena's binds, MemArenaBind)
  if (marena_k2live) {RayFatal("rays while the mem_arena holds this step's K2");}
  LcPass(old);
  Kokkos::fence();
  vgd_tswp += tm.seconds();
  RaySourceCheck();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RaySourceCheck
//! \brief after a build: what its source counted (vray_cnt), over all ranks

void RadiationVet::RaySourceCheck() {
  Kokkos::fence();
  vray_ncall += 1.0;
  // the largest beta^2 of a gas at |v|/c >= 1/2 (VetRayBeta); inputs not finite
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vray_cnt);
  Real all[2] = {h(0), h(1)};
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, all, 2, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (all[1] > 0.0) {RaysBad(static_cast<int>(h(1)), "chi, E, F, T, beta or S");}
  if (all[0] > 0.0) {
    const std::string w =
        "the gas moves at |v|/c >= 1/2 somewhere (the ranks' largest beta^2 "
        "summed: " +
        std::to_string(all[0]) +
        "): the rays' O(v/c) source (chi "
        "Gamma, S Gamma^-4, comoving E0) needs a slow gas";
    // (a state inside a step depends on its dt: its solve fails, and backward Euler or a
    // smaller dt follows.  dt_retry ends the run where no dt helps)
    const bool stage = t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2;
    if (cln_insteady || !(dtr_on || stage)) {RayFatal(w);}
    if (global_variable::my_rank == 0) {
      std::printf("CLEAN WARNING cycle %d t2s %d: rays: %s\n", pmy_pack->pmesh->ncycle,
                  t2_solve, w.c_str());
    }
    RaysBad(0, "");
  }
}

}  // namespace radvet
