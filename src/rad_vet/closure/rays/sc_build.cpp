//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_build.cpp
//! \brief curved-mesh rays: one build (source, tables, sweep, moments).
//!
//!  called from: rad_vet_closure.cpp
//!  calls into: rays/sc_cs_setup.cpp, rays/sc_directions.cpp, rays/sc_setup.cpp,
//!    rays/sc_source.cpp, rays/sc_sph_halo.cpp, rays/sc_sph_sweep.cpp, rays/sc_tables.cpp

#include <algorithm>
#include <cstdio>
#include <iostream>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_edge.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

namespace {
// sin, cos of (theta, phi) of band cell (k, j) on the sp chart (beyond a pole: the
// extended chart, theta < 0 or > pi)
template <class TN, class TP, class TB>
KOKKOS_INLINE_FUNCTION
void ScChartTrig(const bool sth, const bool gph, const TN &thn, const TP &phc,
                 const ScLG &lg, const TB &mb, const int m, const int k, const int j,
                 const int wb, Real &st, Real &ct, Real &sp, Real &cp) {
  const Real th = sth ? thn(m,j) : lg.Th(mb, m, j, wb);
  const Real ph = gph ? phc(m,k) : lg.Ph(mb, m, k, wb);
  st = sin(th);
  ct = cos(th);
  sp = sin(ph);
  cp = cos(ph);
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSource
//! \brief source of a gd build: ln chi, ln S of every cell (VetRaySource) into the band
//! index space of vgd_cs with its lateral band filled exactly (one multi-shell
//! exchange); with several MeshBlocks along x1 also the x1 ghost shells

void RadiationVet::ScSource() {
  MemArenaTail();
  VetRaySource();
  if (vgd_trk) {   // (the lines read vray_cs and fill their own mirrors: no band)
    vgd_cur = DevExeSpace();
    return;
  }
  // every shell: the rays and the closure read the whole column
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int og = vgd_w - indcs.ng, ok = vgd_w - indcs.ks;
  // (several MeshBlocks along x1: the x1 ghost shells, ray_book_local's two deep, its
  // ghost donors' stems)
  const int x1g = (vgd_nb1 > 1) ? ((cln_book && vgd_bkloc) ? std::min(2, indcs.ng) : 1)
                                : 0;
  const int cut = 0;
  const int ilo = indcs.is + cut - x1g, ie = indcs.ie + x1g;
  auto cs_ = vray_cs;
  auto cw_ = vgd_cs;
  // a moving gas: beta too (ScLab); sp: as local r, theta, phi components for the band
  // copies (periodic wedge, nx3 = 1 columns, mirror walls), back to global
  // Cartesian below at each band cell's own (theta, phi)
  const bool dop = ScDop(), sph = dop && pmy_pack->pmesh->use_spherical_polar;
  const int wb = vgd_w;
  const bool sth_ = vgd_sth, pol_ = vgd_pol, gph_ = vgd_gband;
  auto thn_ = vgd_thn;
  auto phc_ = vgd_phc;
  const ScLG lg_ = vgd_lg;
  auto &mbsize = pmy_pack->pmb->mb_size;
  if (cln_poisonon) {   // (dbg_poison: the lateral band before its fill, shells ilo .. ie)
    const int k0 = indcs.ks + ok, k1 = indcs.ke + ok, j0 = indcs.js + og;
    const int j1 = indcs.je + og;
    const Real pv = cln_poison;
    par_for("vet_vgd_cspoison", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0,
            cw_.extent_int(1) - 1, 0, cw_.extent_int(2) - 1, 0, cw_.extent_int(3) - 1,
            ilo, ie,
    KOKKOS_LAMBDA(const int m, const int v, const int k, const int j, const int i) {
      if (k < k0 || k > k1 || j < j0 || j > j1) cw_(m,v,k,j,i) = pv;
    });
  }
  par_for("vet_vgd_csw", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, indcs.ks,
          indcs.ke, indcs.js, indcs.je, ilo, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    cw_(m,0,k+ok,j+og,i) = cs_(m,0,k,j,i);
    cw_(m,1,k+ok,j+og,i) = cs_(m,1,k,j,i);
    if (!dop) {return;}
    const Real bx = cs_(m,2,k,j,i), by = cs_(m,3,k,j,i), bz = cs_(m,4,k,j,i);
    if (!sph) {
      cw_(m,2,k+ok,j+og,i) = bx;
      cw_(m,3,k+ok,j+og,i) = by;
      cw_(m,4,k+ok,j+og,i) = bz;
      return;
    }
    Real st, ct, sp, cp;
    ScChartTrig(sth_, gph_, thn_, phc_, lg_, mbsize, m, k + ok, j + og, wb, st, ct, sp,
                cp);
    cw_(m,2,k+ok,j+og,i) = st*(cp*bx + sp*by) + ct*bz;
    cw_(m,3,k+ok,j+og,i) = ct*(cp*bx + sp*by) - st*bz;
    cw_(m,4,k+ok,j+og,i) = cp*by - sp*bx;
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
    // (the band's filled depth, the one rule ScOvGeo's edge flags read too)
    ws = ScBandFillDepth(vgd_w, vgd_nb1, vgd_wlv, vgd_lcl, indcs.nx1,
                         vgd_thmir || vgd_thvac);
  }
  if (vgd_csg) {   // the cs band copies
    ScCsSource();
  } else {
    ScHaloCs(vgd_cs, ilo, ie, ws);
  }
  vgd_csgate.clear();
  if (!sph) {return;}
  // sp: global Cartesian at the band cell's (theta, phi) of the extended chart; beyond
  // a pole the copy is the partner's (r, theta, phi): its theta, phi unit vectors are
  // minus the chart's
  const int c2 = indcs.nx2 + 2*wb, c3 = indcs.nx3 + 2*wb;
  par_for("vet_vgd_csb", vgd_cur, 0, pmy_pack->nmb_thispack - 1, 0, c3 - 1, 0, c2 - 1,
          ilo, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real st, ct, sp, cp;
    ScChartTrig(sth_, gph_, thn_, phc_, lg_, mbsize, m, k, j, wb, st, ct, sp, cp);
    const Real s = (pol_ && st < 0.0) ? -1.0 : 1.0;
    const Real br = cw_(m,2,k,j,i), bt = s*cw_(m,3,k,j,i), bp = s*cw_(m,4,k,j,i);
    const Real bh = st*br + ct*bt;   // (cylindrical radial)
    cw_(m,2,k,j,i) = cp*bh - sp*bp;
    cw_(m,3,k,j,i) = sp*bh + cp*bp;
    cw_(m,4,k,j,i) = ct*br - st*bt;
  });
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
  // the set's angle (fixed sets: 0; a rotating set: its block's, switched abruptly at
  // the step-aligned block boundary, with the x1 baths' sums of the new set)
  const Real al = (vgd_slab == 1) ? ScSlabKey(RotBlock(pmy_pack->pmesh->ncycle))
                                  : RotAngle(pmy_pack->pmesh->ncycle);
  if (al != vgd_alpha) {
    Kokkos::Timer tt;
    ScTables(al);
    if (ScRotOn() && vgd_hin.is_allocated()) ScHalfSumSet();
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
  {   // (the TD rays: I^n's shells; a switched set: I^n remapped onto it)
    if (vgd_tds.is_allocated()) {HrTdBase();} else {HrTdInit();}
    if (!vgd_trk) {HrTdRemap();}
    // (a read below the stored shells is a crash on the host, wrong memory on a GPU)
    const int n1 = pmy_pack->pmesh->mb_indcs.nx1;
    bool ok = true;
    for (const RayArr5D *a : {&vgd_tds, &vgd_tdp, &vgd_tdo}) {
      ok = ok && (vgd_trk || !a->is_allocated() || a->extent_int(1) == n1 - vgd_tdb0);
    }
    for (int m = 0; m < pmy_pack->nmb_thispack; ++m) {
      const int c = std::max(vray_icut - vgd_x1lv[m]*n1, 0);
      ok = ok && (vgd_trk || c >= n1 || (vgd_tdmh[m] >= 0 && c >= vgd_tdb0));
    }
    if (!ok) {
      ScFatal("the stored rays (from shell " + std::to_string(vgd_tdb0) + ") do not "
              "cover the sweep from the ray cut " + std::to_string(vray_icut));
    }
  }
  // a time step without a stored light (a restart file without one, or of other lines): its
  // old light is the steady light of the present state, swept first (TraceRays)
  if (vgd_tdf && vgd_tdq > 0.0 && !(vgd_trk && trk_old == 0)) {
    vgd_tdnl = true;
    vgd_tdnq = vgd_tdq;
    vgd_tdn1 = vgd_tds1;
    vgd_tdq = 0.0;
    vgd_tds1 = false;
    ScSource();   // (as I^0's: from the state alone)
    if (global_variable::my_rank == 0) {
      std::printf("<rad_vet> NOTE cycle %d: no stored light at this step's start, it starts "
                  "from the steady light of the present state\n",
                  pmy_pack->pmesh->ncycle);
    }
  }
  tm.reset();
  ScPoisonBand(vgd_i);   // (dbg_poison only)
  ScSweepX1();   // (ScSweep; x1 periodic slab: its passes)
  Kokkos::fence();
  vgd_tswp += tm.seconds();
  ScPost();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScPost
//! \brief after the sweep(s) of a build: the GPU halo's error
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
  // (vgd_i's out-of-slab reads ride in slot 4: one copy on the device, no extra sync)
  if (vgd_i.oos.extent(0) > 0) {
    Kokkos::deep_copy(DevExeSpace(), Kokkos::subview(vray_cnt, 4),
                      Kokkos::subview(vgd_i.oos, 0));
  }
  Kokkos::deep_copy(vgd_pin_cnt, vray_cnt);
  vray_nclamp = vgd_pin_cnt(0);
  // all ranks: the reads beyond the band, clamped and counted (sweep exactness), and the
  // largest beta^2 of a gas at |v|/c >= 1/2 (VetRayBeta); inputs not finite; this
  // build's diffusion intensities at the inner or cut face clipped at 0 (ScInnerFace)
  Real all[5] = {vray_nclamp, vgd_pin_cnt(1), vgd_pin_cnt(2), vgd_pin_cnt(3),
                 vgd_pin_cnt(4)};
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, all, 5, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  // a read outside a shell's slab of the ragged rays (it returns a stand-in slot, the
  // paired chi and S do not): FATAL (the slab is vgd_i's declared valid range)
  if (all[4] > 0.0) {
    ScFatal("reads outside a shell's slab of the ragged rays (all ranks: " +
            std::to_string(all[4]) + ") at cycle " +
            std::to_string(pmy_pack->pmesh->ncycle) + ": a band too shallow for a reader");
  }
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
            "Gamma, S Gamma^-4, comoving E0) needs a slow gas");
  }
  // the band is capped at the block size: a read beyond it is clamped (inexact).
  // Fatal; on the cubed sphere every clamped read counts (the depth there is a bound with
  // margin, not an exact reach), with the overlap foot and on the full sphere (a depth
  // set for vet_gd_band_colat)
  if (vgd_nclamp_all > vgd_nclamp_seen) {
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
