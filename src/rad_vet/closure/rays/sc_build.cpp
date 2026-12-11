//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_build.cpp
//! \brief curved-mesh rays: one build (source, tables, sweep, moments).
//!
//!  called from: rad_vet_closure.cpp, rad_vet_closure_ring.cpp
//!  calls into: rays/sc_cs_setup.cpp, rays/sc_directions.cpp, rays/sc_setup.cpp,
//!    rays/sc_source.cpp, rays/sc_sph_halo.cpp, rays/sc_sph_sweep.cpp, rays/sc_tables.cpp

#include <algorithm>
#include <iostream>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSource
//! \brief source of a gd build: ln chi, ln S of every cell (VetRaySource) into the band
//! index space of vgd_cs with its lateral band filled exactly (one multi-shell
//! exchange); with several MeshBlocks along x1 also the x1 ghost shells

void RadiationVet::ScSource() {
  VetRaySource();
  // every shell: the rays and the closure read the whole column
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int og = vgd_w - indcs.ng, ok = vgd_w - indcs.ks, x1g = (vgd_nb1 > 1) ? 1 : 0;
  const int cut = 0;
  const int ilo = indcs.is + cut - x1g, ie = indcs.ie + x1g;
  auto cs_ = vray_cs;
  auto cw_ = vgd_cs;
  par_for("vet_vgd_csw", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, indcs.ks,
          indcs.ke, indcs.js, indcs.je, ilo, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    cw_(m,0,k+ok,j+og,i) = cs_(m,0,k,j,i);
    cw_(m,1,k+ok,j+og,i) = cs_(m,1,k,j,i);
  });
  vgd_cur = DevExeSpace();
  // several x1 levels: the band of the swept levels' blocks only (a level below the ray
  // cut is not swept, and every other read of vgd_cs is the block's own column), to
  // the swept levels' deepest read (vgd_wlv: no upwind stencil reaches deeper)
  vgd_csgate.clear();
  int ws = vgd_w;
  if (vgd_nb1 > 1) {
    ScCutSet();
    vgd_csgate.resize(vgd_nb1);
    for (int lv = 0; lv < vgd_nb1; ++lv) {
      vgd_csgate[lv] = (vgd_lcl[lv] < indcs.nx1) ? 1 : 0;
    }
    if (static_cast<int>(vgd_wlv.size()) == vgd_nb1 && !vgd_thmir && vgd_thvac == 0) {
      ws = 0;
      for (int lv = 0; lv < vgd_nb1; ++lv) {
        if (vgd_lcl[lv] < indcs.nx1) {ws = std::max(ws, vgd_wlv[lv]);}
      }
      ws = std::max(1, std::min(ws, vgd_w));
    }
  }
  if (vgd_csg) {   // the cs band copies
    ScCsSource();
  } else {
    ScHaloCs(vgd_cs, ilo, ie, ws);
  }
  vgd_csgate.clear();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBuild
//! \brief the gd build: source and first shell (VetRaySource),
//! sweep(s), exact per shell (a reflecting outer x1 face reads the previous build),
//! moments; timed per part (fenced)

void RadiationVet::ScBuild() {
  Kokkos::Timer tm;
  ScSource();
  Kokkos::fence();
  vgd_tsrc += tm.seconds();
  // the set's angle (fixed sets: 0; rotating sets are swept on the ring, RingMoments)
  const Real al = (vgd_slab == 1) ? ScSlabKey(RotBlock(pmy_pack->pmesh->ncycle))
                                  : RotAngle(pmy_pack->pmesh->ncycle);
  if (al != vgd_alpha) {
    Kokkos::Timer tt;
    ScTables(al);
    vgd_ttab += tt.seconds();
  }
  ScSweepPost();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSweepPost
//! \brief sweep part of a gd build with the current tables, and ScPost

void RadiationVet::ScSweepPost() {
  Kokkos::Timer tm;
  // the per-shell halo makes one sweep exact
  vgd_cur = DevExeSpace();
  ScCutSet();
  {   // (the TD rays: I^n's shells)
    if (vgd_tds.is_allocated()) {HrTdBase();} else {HrTdInit();}
  }
  tm.reset();
  ScSweepX1();   // (ScSweep; x1 periodic slab: its passes)
  Kokkos::fence();
  vgd_tswp += tm.seconds();
  ScPost();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScPost
//! \brief after the sweep(s) of a build (also ring's): the GPU halo's error
//! flag, the clamp check over all ranks

void RadiationVet::ScPost() {
  Kokkos::fence();
  ScIpcCheck();
  vray_ncall += 1.0;
  // persistent pinned buffer
  if (vgd_pin_cnt.extent(0) != vray_cnt.extent(0)) {
    vgd_pin_cnt = Kokkos::View<Real*, Kokkos::SharedHostPinnedSpace>("vet_vgd_pin_cnt",
                                                                     vray_cnt.extent(0));
  }
  Kokkos::deep_copy(vgd_pin_cnt, vray_cnt);
  vray_nclamp = vgd_pin_cnt(0);
  // all ranks: the reads beyond the band, clamped and counted (sweep exactness), and the
  // largest beta^2 of a gas at |v|/c >= 1/2 (VetRayBeta); inputs not finite; this
  // build's diffusion intensities at the inner or cut face clipped at 0 (ScInnerFace)
  Real all[4] = {vray_nclamp, vgd_pin_cnt(1), vgd_pin_cnt(2), vgd_pin_cnt(3)};
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, all, 4, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  vgd_nclamp_all = all[0];
  if (all[3] > 0.0) {
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> rays cycle " << pmy_pack->pmesh->ncycle << ": " << all[3]
                << " diffusion intensities at the inner / cut face clipped at 0 (all "
                << "ranks)" << std::endl;
    }
    Kokkos::deep_copy(Kokkos::subview(vray_cnt, 3), 0.0);
  }
  if (all[2] > 0.0) {
    RaysBad(static_cast<int>(vgd_pin_cnt(2)), "chi, E, F, T, beta or S");
  }
  if (all[1] > 0.0) {
    ScFatal("the gas moves at |v|/c >= 1/2 somewhere (the ranks' largest beta^2 "
            "summed: " + std::to_string(all[1]) + "): the rays' O(v/c) source (chi "
            "Gamma, S Gamma^-4, E' = E - 2 beta.F/c) needs a slow gas");
  }
  // the band is capped at the block size: a read beyond it is clamped (inexact).
  // Fatal; on the cubed sphere every clamped read counts (the depth there is a bound with
  // margin, not an exact reach), with the overlap foot and on the full sphere (a depth
  // set for vet_gd_band_colat)
  if ((vgd_capped || vgd_csg || vgd_foot || vgd_pol) &&
      vgd_nclamp_all > vgd_nclamp_seen) {
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> vet_gd: " << (vgd_nclamp_all - vgd_nclamp_seen)
                << " lateral reads were CLAMPED to the band (all ranks) at cycle "
                << pmy_pack->pmesh->ncycle << ": the MeshBlocks are smaller than the "
                << "near-tangent reach, the sweep is not exact" << std::endl;
    }
    ScFatal(vgd_pol ? "clamped lateral reads near a pole: lower vet_gd_band_colat" :
            "clamped lateral reads (MeshBlocks too small for the reach): use larger "
            "MeshBlocks");
  }
}

}  // namespace radvet
