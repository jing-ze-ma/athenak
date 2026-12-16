//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure_td.cpp
//! \brief the time-dependent ray state: I^n made at the first sweep, kept at an accepted
//! step, the SDIRK2 stage vector, its restart channels (HrTd*).

#include <math.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "eos/eos.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "utils/deep_copy_across.hpp"
#include "utils/imex_sdirk2.hpp"

using deep_copy_across::DeepCopyAcross;

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdStart
//! \brief before a ray build: the backward-Euler step weights. The ray state I^n
//! (vgd_tds, stored shells only, outside the mem_arena) is made once by HrTdInit

void RadiationVet::HrTdStart() {
  Mesh *pm = pmy_pack->pmesh;
  // I^n is made at the first sweep, once the ray cut is known (HrTdInit, ScSweepPost)
  if (!vgd_tds.is_allocated()) vgd_tdf = !vgd_tdloc && vgd_tdrh.extent_int(0) == 0;
  // a build that is not an accepted step's, once I^n exists: the moments of I^n itself
  // (tdq < 0; TraceRays resets it)
  if (!(vgd_tdq > 0.0) && !vgd_tdf && !cln_insteady) vgd_tdq = -1.0;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdInit
//! \brief makes I^n at the first sweep: a restart file's channels, else the start
//! state's: hrflux_rays_td_init = static the first build's static sweep (TraceRays),
//! local the cells' E, isotropic

void RadiationVet::HrTdInit() {
  Mesh *pm = pmy_pack->pmesh;
  auto fatal = [](const std::string &w) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "<rad_vet>/hrflux_rays_td: " << w << std::endl;
    std::exit(EXIT_FAILURE);
  };
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  // a restart file without I^n: the rays start from the restart state as a fresh run
  const int o = HrTdOff();
  const bool rf = vgd_tdrh.extent_int(0) == nmb && o >= 0;
  if (pm->ncycle > 0 && !rf && global_variable::my_rank == 0) {
    std::cout << "<rad_vet> NOTE hrflux_rays_td: the restart file has no I^n, the rays "
              << "start from the restart state (hrflux_rays_td_init = "
              << (vgd_tdloc ? "local" : "static") << ")"
              << std::endl;
  }
  if (t2_beonly) vgd_tds2 = false;   // SDIRK2 rays follow the moments' stages
  if (!vgd_i.d.is_allocated()) fatal("no ray layout (ScInit) before the first build");
  HrTdBase();
  vgd_tdf = !rf && !vgd_tdloc;   // static start: I^0 the first build's sweep (TraceRays)
  auto &id = pm->mb_indcs;
  const int w = vgd_w, b0 = id.is + vgd_tdb0, ks = id.ks, js = id.js;
  auto ts = vgd_tds;
  auto tm = vgd_tdm;
  auto u0_ = u0;
  const bool loc = !rf && vgd_tdloc;
  // the file's channels q .. q + n - 1 (on the host, vgd_tdrh) into dst (ts's layout),
  // a MeshBlock's kHrTdRstC channels at a time through the device: the same values
  auto load = [&](const RayArr5D &dst, const int q) {
    for (int m = 0; m < nmb; ++m) {
      const int ms = vgd_tdmh[m];
      if (ms < 0) continue;
      for (int c = 0; c < n; c += kHrTdRstC) {
        const int nc = std::min(n - c, kHrTdRstC);
        DvceArray4D<Real> t(Kokkos::view_alloc("vet_hr_tdrc",
                                               Kokkos::WithoutInitializing),
                            nc, vgd_tdrh.extent_int(2), vgd_tdrh.extent_int(3),
                            vgd_tdrh.extent_int(4));
        DeepCopyAcross(t, Kokkos::subview(vgd_tdrh, m, std::make_pair(q + c, q + c + nc),
                                          Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
        par_for("vet_hr_tdi", DevExeSpace(), 0, dst.extent_int(1) - 1, 0, id.nx2 - 1, 0,
                id.nx3 - 1, 0, nc - 1,
        KOKKOS_LAMBDA(const int i, const int j, const int k, const int d) {
          dst(ms,i,j,k,c+d) = t(d,k+ks,j+js,i+b0);
        });
      }
    }
  };
  if (loc) {   // local: I^0_d = max(E, 0) of the cell
    par_for("vet_hr_tdi", DevExeSpace(), 0, nmb - 1, 0, ts.extent_int(1) - 1, 0,
            id.nx2 - 1, 0, id.nx3 - 1, 0, n - 1,
    KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
      if (tm(m) < 0) return;
      ts(tm(m),i,j,k,d) = fmax(u0_(m,VET_E,k+ks,j+js,i+b0), 0.0);
    });
  } else if (rf) {   // a restart's file
    load(ts, o);
  }
  vgd_tdal = loc;   // (isotropic: the set of the build that keeps it, HrTdKeep)
  // a restart: the sweep's lagged reads (slab) and a reflecting top's cln_top
  // (ScTopMirror) as after the build the file holds: the swept shells of I^n, the band
  // exchanged shell by shell, both passes
  if (rf) {   // I^n's set and iw's E^n, the last two channels
    vgd_tda = vgd_tdrh(0, vgd_tdrh.extent_int(1) - 1, ks, js, id.is);
  }
  // closure_one = late: the file's BDF2 history I^{n-1} and its time (HrTdRst)
  vgd_tdook = false;
  vgd_tdoa = -1.0e300;   // (a file without the set of I^{n-1}: a rotating set sweeps)
  if (rf && HrTdFileOld()) {
    const Real lt = vgd_tdrh(0, o + 2*n, ks, js, id.is);
    if (vgd_tdrh.extent_int(1) - o == 2*n + 4) {
      vgd_tdoa = vgd_tdrh(0, o + 2*n + 1, ks, js, id.is);
    }
    if (lt > -1.0e299) {
      HrTdOldSync();
      if (!vgd_tdo.is_allocated()) {
        vgd_tdo = RayArr5D(Kokkos::view_alloc("vet_hr_tdo",
                                                       Kokkos::WithoutInitializing),
                                    ts.layout());
      }
      load(vgd_tdo, o + n);
      vgd_tdohv = false;
      vgd_tdot = lt;
      vgd_tdook = true;
      // a fixed set: I^{n-1}'s set is I^n's (HrTdAccept's vgd_tdoa = vgd_tdpa)
      if (vgd_tdoa < -1.0e299 && !ScRotOn()) vgd_tdoa = vgd_tda;
    }
  }
  if (rf) {
    auto vi = HrTdVi();
    par_for("vet_hr_tdvi", DevExeSpace(), 0, nmb - 1, 0, ts.extent_int(1) - 1, 0,
            id.nx2 - 1, 0, id.nx3 - 1, 0, n - 1,
    KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
      vi(m,d,k+w,j+w,i+b0) = (tm(m) >= 0) ? Real(ts(tm(m),i,j,k,d)) : -1.0;
    });
    const bool hw = vgd_hinw;
    // cubed sphere and a lent band (vet_gd_band_ring): the sweep reads no lagged band
    for (int i = b0; i <= id.ie && !vgd_csg && vgd_i.offc.extent(0) == 0; ++i) {
      for (int p = 0; p < 2; ++p) {
        vgd_hinw = (p == 0);
        ScHalo(vgd_i, n, i, i, w, true);
      }
    }
    vgd_hinw = hw;
  }
  if (rf && cln_scmem) ScTopCopy();   // (a reflecting top's cln_top, from I^n)
  if (rf) {
    vgd_tdrcyc = pm->ncycle;
    vgd_tdrta = vgd_tda;
    if (cln_top.is_allocated()) {
      vgd_tdrtop = DvceArray5D<Real>("vet_hr_rtop", cln_top.layout());
      Kokkos::deep_copy(vgd_tdrtop, cln_top);
    }
  } else if (pm->ncycle > 0) {
    vgd_tdrcyc = -2 - pm->ncycle;   // (no I^n in the file: a redo makes I^0 again)
  }
  vgd_tdr = DvceArray5D<Real>();
  vgd_tdrh = HostArray5D<Real>();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdRedo
//! \brief a redo of a restart's first step (dt_retry, stage fallback): the checkpoints
//! precede its load, so cln_top and vgd_tda are the file's again (HrTdInit). A file
//! without I^n: the discarded attempt's I^0 goes, so the redo's first build makes it
//! again and takes the same closure (kept, the build would read I^0's moments instead)

void RadiationVet::HrTdRedo() {
  if (vgd_tdrcyc == -2 - pmy_pack->pmesh->ncycle) {
    vgd_tds = RayArr5D();
    vgd_tdp = RayArr5D();
    return;
  }
  if (vgd_tdrcyc != pmy_pack->pmesh->ncycle) return;
  vgd_tda = vgd_tdrta;
  if (vgd_tdrtop.is_allocated()) {
    cln_top = DvceArray5D<Real>("cln_top", vgd_tdrtop.layout());
    Kokkos::deep_copy(cln_top, vgd_tdrtop);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdAccept
//! \brief an accepted step (after the dt_retry check, so a discarded attempt keeps I^n):
//! the rays' backward-Euler (or SDIRK2 stage-2) step from I^n; vgd_i is then I^{n+1}

void RadiationVet::HrTdAccept() {
  if (cln_redo_n == -2) {cln_redo_n = -1; return;}   // ClosureRedo made this step's sweep
  Mesh *pm = pmy_pack->pmesh;
  // hrflux_rays_td_sdirk2: stage 2 from this step's stage-1 vector, else backward Euler;
  // an sdirk2 step's closure sets are the stage-1 ones (ClosureIterate): the rays only
  // advance; a backward-Euler step's build is the t^{n+1} set
  const bool sd = vgd_tds2ok && vgd_tdst[0] == pm->time && vgd_tdst[1] == pm->dt;
  const bool s2 = sd && vgd_tds2;
  // stage 2 swept the rays (HrTdStage2Ok): its I^{n+1}, in vgd_tdp, is the step's
  const bool done = s2 && vgd_td2st[0] == pm->time && vgd_td2st[1] == pm->dt;
  // closure_builds = 1: I^{n+1} from the stage-1 history, no sweep
  const bool one = s2 && !done && HrTdOneReady();
  vgd_td2st[0] = vgd_td2st[1] = -1.0;
  vgd_tdq = 1.0/(c_light*pm->dt*(s2 ? imex_sdirk2::Gamma() : 1.0));
  if (cln_feedback && vray_ready && !done && !one) {   // (step end)
    VetRayBeta();
    vray_bft = -1.0;
  }
  if (s2) {
    std::swap(vgd_tds, vgd_tdp);
    std::swap(vgd_tda, vgd_tdpa);
  }
  // closure_one = late: I^n (vgd_tdp after a stage-2 sweep) is the next BDF2 history
  if (cln_late) {
    HrTdOldSync();
    vgd_tdook = done;
    if (done) {
      std::swap(vgd_tdp, vgd_tdo);
      vgd_tdot = pm->time;
      vgd_tdoa = vgd_tdpa;   // (the set of I^n, swapped above)
    }
    vgd_tdohv = false;   // (the host copy is no longer I^{n-1})
  }
  vgd_tdx = RayArr5D();   // (a switch's remap: I^n is the new set's now)
  // SDIRK2 rays: vgd_tdp is dead here (HrTdStage1Vec makes it again), so the dump and
  // the builds hold one array
  vgd_tdp = RayArr5D();
  if (done) {
    cln_havec = false;
  } else if (one) {
    HrTdOneAccept();
    cln_havec = false;
  } else if (sd) {
    vgd_tdnm = true;   // the next stage closure rewrites cln_s (ClosureExtrap)
    RayBuild();
    vgd_tdnm = false;
    cln_havec = false;
  } else {
    ClosureAfterSolve();
    CellsWithoutRays();
  }
  if (cln_raybad) RadVetFatal("the rays of an accepted step are not finite");
  HrTdOneShift();
  vgd_tdq = 0.0;
  vgd_tdst[0] = vgd_tdst[1] = -1.0;
  vgd_tds2ok = false;
  vgd_tdrcyc = -1;
  vgd_tdrtop = DvceArray5D<Real>();
  DbgSums("acc");   // (dbg_rst_sums)
  // closure_one = late: the new I^{n-1}'s host copy for a redo, overlapped with stage 1
  if (vgd_tdoh_on && cln_late && vgd_tdook && vgd_tdo.is_allocated()) HrTdOldPut(true);
  if (vgd_tds2 && cln_verbose > 1) {
    Real nl = 0.0;
    Kokkos::deep_copy(nl, Kokkos::subview(vgd_tdl, 0));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &nl, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (global_variable::my_rank == 0) {
      std::printf("hrflux_rays_td cycle %d: BDF2 history clipped at %.0f points\n",
                  pm->ncycle, nl);
    }
    Kokkos::deep_copy(vgd_tdl, 0.0);
  }
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::HrTdStage2Ok
//! \brief stage 2 sweeps the rays for its closure: this step's stage-1 vector is made
//! (SDIRK2 rays, the stage-1 stamp)

bool RadiationVet::HrTdStage2Ok() const {
  const Mesh *pm = pmy_pack->pmesh;
  return vgd_tds2 && vgd_tdp.is_allocated() && vgd_tdst[0] == pm->time &&
         vgd_tdst[1] == pm->dt && !HrTdOneReady();
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::HrTdOneReady
//! \brief closure_builds = 1: this step needs no second build. Its stage-1 sweep Y1 is
//! kept (vgd_y1c, stamp), the last accepted step's (vgd_y1o) is valid and earlier, the
//! stage-2 closure is ClosureExtrap's line through two stage-1 sets (its usec), no
//! rotating set (the history would straddle a switch), and the set of I^n is the current
//! one

bool RadiationVet::HrTdOneReady() const {
  const Mesh *pm = pmy_pack->pmesh;
  const Real time = pm->time;
  return cln_builds == 1 && !cln_late && !ScRotOn() && vgd_tds2 && vgd_y1ok &&
         vgd_y1st[0] == time && vgd_y1st[1] == pm->dt && vgd_y1t < time &&
         vgd_alpha == vgd_tda && cln_have_c && !cln_cand_be && cln_have_n &&
         cln_tn < time && cln_tm > cln_tn && vgd_y1c.is_allocated() &&
         vgd_y1o.is_allocated();
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::HrTdLateReady
//! \brief closure_one = late, stage 1: no sweep. Its closure is ClosureExtrap's line
//! through two t^{n+1} sets (cln_used1), the BDF2 history I^{n-1} is valid and earlier,
//! and I^n and I^{n-1} are on the current set. A rotating set: the step that produced
//! I^{n-1} made the older of the two sets too, so on the switch step and the next, whose
//! histories straddle the switch, stage 1 sweeps (two builds); after them one build

bool RadiationVet::HrTdLateReady() const {
  const Mesh *pm = pmy_pack->pmesh;
  // a rotating set: this step's set (as ScBuild takes it; vgd_alpha is still the last
  // build's at stage 1 of a switch step)
  bool rok = true;
  if (ScRotOn()) {
    Real key = RotAngle(pm->ncycle);
    if (vgd_slab == 1) {
      const Real tp = 2.0*M_PI, b = vsc_rot ? VetRotBeta(RotBlock(pm->ncycle)) : 0.0;
      key = b - tp*std::floor(b/tp);
    }
    rok = (vgd_tda == key && vgd_tdoa == key);
  }
  return cln_late && rok && vgd_tds2 && cln_used1 && vgd_tdook &&
         vgd_tdot < pm->time && vgd_alpha == vgd_tda && HrTdOldHave() &&
         vgd_tds.is_allocated();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdLatePrep
//! \brief closure_one = late, a restart's first stage 1 with a file that holds I^n and
//! I^{n-1}: the rays' layout, tables and cut, and I^n, I^{n-1} from the file without a
//! sweep (as ScBuild's start and ScSweepPost's HrTdInit), so the step takes the one
//! build as the straight run does

void RadiationVet::HrTdLatePrep() {
  if (!cln_late || vgd_tds.is_allocated()) return;
  const int o = HrTdOff();
  if (vgd_tdrh.extent_int(0) != pmy_pack->nmb_thispack || o < 0 || !HrTdFileOld()) {
    return;
  }
  if (!vgd_on && vgd_slab < 0) ScSlabSelect();
  if (!vray_ready) VetRayInit();
  const Real al = (vgd_slab == 1) ? ScSlabKey(RotBlock(pmy_pack->pmesh->ncycle))
                                  : RotAngle(pmy_pack->pmesh->ncycle);
  // a rotating set's switch step: two builds anyway (HrTdLateReady), its first build
  // turns tables and bath sums from the last step's set (ScBuild), as the straight run
  if (al != vgd_alpha && ScRotOn()) return;
  if (al != vgd_alpha) ScTables(al);
  vgd_cur = DevExeSpace();
  // the file's ray cut (RayCut has not run yet): I^n, I^{n-1} on the run's shells, not
  // the full radius (the first build's HrTdBase would cut them there)
  // and the wanted cut of the last RayCut (HrTdBase's capacity), as the straight run
  if (cln_rcut_on && cln_init && cln_rcut >= 0) {
    vray_icut = cln_rcut;
    vray_itgt = cln_rcut_want;
  }
  ScCutSet();
  HrTdInit();
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::HrTdLate2
//! \brief closure_one = late, stage 2: stage 1 did not sweep (no stage-1 stamp of this
//! step), so stage 2's sweep is the rays' BDF2 step

bool RadiationVet::HrTdLate2() const {
  const Mesh *pm = pmy_pack->pmesh;
  return HrTdLateReady() &&
         (cln_ldiag || !(vgd_tdst[0] == pm->time && vgd_tdst[1] == pm->dt));
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdBdfVec
//! \brief closure_one = late: the BDF2 step as one sweep, I^{n+1} - dt/a0 R(I^{n+1}) = V,
//! w = dt/dt_{n-1}, a0 = (1 + 2w)/(1 + w), V = ((1 + w) I^n - w^2/(1 + w) I^{n-1})/a0
//! in vgd_tdp (clipped at 0, counted; -1 where I^n is), q = a0/(c dt); stamps the step

void RadiationVet::HrTdBdfVec() {
  Mesh *pm = pmy_pack->pmesh;
  const Real w = pm->dt/(pm->time - vgd_tdot);
  const Real a0 = (1.0 + 2.0*w)/(1.0 + w);
  const Real b1 = (1.0 + w)/a0, b2 = w*w/((1.0 + w)*a0);
  vgd_tdpa = vgd_alpha;   // (V from I^n, I^{n-1}, both on the current set)
  // V over I^{n-1} in place (its buffer becomes vgd_tdp): a stage vector left by a
  // discarded attempt goes first, so I^n, I^{n-1} and V never take three arrays.
  // I^{n-1} to the pinned host first (async, ordered before the kernel on the stream;
  // read only by a redo, HrTdOldDev), unless that copy is already the current one
  // (rays_td_old = device: V in its own array, I^{n-1} kept on the device)
  if (vgd_tdoh_on) {
    vgd_tdp = RayArr5D();
    HrTdOldDev();
    HrTdOldSync();   // (the accepted step's copy, HrTdOldPut)
    if (!vgd_tdohv) HrTdOldPut(false);
  } else if (!vgd_tdp.is_allocated()) {
    vgd_tdp = RayArr5D(Kokkos::view_alloc("vet_hr_tds",
                                                   Kokkos::WithoutInitializing),
                                vgd_tds.layout());
  }
  auto ts = vgd_tds;
  auto tp = vgd_tdoh_on ? vgd_tdo : vgd_tdp;
  auto to = vgd_tdo;
  auto tm = vgd_tdm;
  auto tdl_ = vgd_tdl;
  const int nd = ts.extent_int(4), nk3 = ts.extent_int(3), nj2 = ts.extent_int(2);
  const int ni1 = ts.extent_int(1);
  Real ncl = 0.0;
  Kokkos::parallel_reduce("vet_hr_bdf", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          static_cast<int64_t>(pmy_pack->nmb_thispack)*ni1*nj2*nk3*nd),
  KOKKOS_LAMBDA(const int64_t t, Real &c) {
    const int d = t % nd, k = (t/nd) % nk3, j = (t/(nd*nk3)) % nj2;
    const int i = (t/(static_cast<int64_t>(nd)*nk3*nj2)) % ni1;
    const int m = t/(static_cast<int64_t>(nd)*nk3*nj2*ni1), s = tm(m);
    if (s < 0) return;
    const Real in = ts(s,i,j,k,d), io = to(s,i,j,k,d);
    if (in < 0.0) {tp(s,i,j,k,d) = in; return;}
    Real v = (io < 0.0) ? in : b1*in - b2*io;
    if (v < 0.0) {v = 0.0; c += 1.0;}
    tp(s,i,j,k,d) = v;
  }, Kokkos::Sum<Real>(ncl));
  if (ncl > 0.0) {
    par_for("vet_hr_bdfn", DevExeSpace(), 0, 0,
            KOKKOS_LAMBDA(const int) {tdl_(0) += ncl;});
  }
  if (vgd_tdoh_on) {
    vgd_tdp = vgd_tdo;
    vgd_tdo = RayArr5D();
  }
  vgd_tdq = a0/(c_light*pm->dt);
  vgd_tdst[0] = pm->time;
  vgd_tdst[1] = pm->dt;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdOldDev
//! \brief closure_one = late: I^{n-1} back on the device from its pinned host copy (a
//! redo's HrTdBdfVec, a re-make, a dump), in ts's layout; the copy stays valid

void RadiationVet::HrTdOldDev() {
  if (vgd_tdo.is_allocated() || !vgd_tdohv) return;
  HrTdOldSync();
  bool same = true;
  for (int r = 0; r < 5; ++r) same = same && vgd_tdoh.extent(r) == vgd_tds.extent(r);
  if (!same) RadVetFatal("HrTdOldDev: the host copy of I^{n-1} is not in I^n's layout");
  vgd_tdo = RayArr5D(Kokkos::view_alloc("vet_hr_tds",
                                                 Kokkos::WithoutInitializing),
                              vgd_tds.layout());
  Kokkos::deep_copy(vgd_tdo, vgd_tdoh);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdOldPut
//! \brief I^{n-1} (vgd_tdo) into its pinned host copy: async on vgd_tdox after the
//! device's queued work (the accepted step's end, read at the next HrTdBdfVec at the
//! earliest), or ordered on the device stream (async = false)

void RadiationVet::HrTdOldPut(const bool async) {
  HrTdOldSync();
  bool same = true;
  for (int r = 0; r < 5; ++r) same = same && vgd_tdoh.extent(r) == vgd_tdo.extent(r);
  if (!same) {
    vgd_tdoh = decltype(vgd_tdoh)();
    vgd_tdoh = decltype(vgd_tdoh)(Kokkos::view_alloc("vet_hr_tdoh",
                                                     Kokkos::WithoutInitializing),
                                  vgd_tdo.layout());
  }
  if (async) {
    if (!vgd_tdoxi) {
      vgd_tdox = Kokkos::Experimental::partition_space(DevExeSpace(), 1)[0];
      vgd_tdoxi = true;
    }
    // the copy waits on the device for the stream's queued work (I^{n-1}'s writers), not
    // the host (a fence here stalled the step: +1.6 % s/cycle on an L4, c459-c461)
#if defined(KOKKOS_ENABLE_CUDA)
    cudaEvent_t ev;
    cudaEventCreateWithFlags(&ev, cudaEventDisableTiming);
    cudaEventRecord(ev, DevExeSpace().cuda_stream());
    cudaStreamWaitEvent(vgd_tdox.cuda_stream(), ev, 0);
    cudaEventDestroy(ev);
#elif defined(KOKKOS_ENABLE_HIP)
    hipEvent_t ev;
    (void)hipEventCreateWithFlags(&ev, hipEventDisableTiming);
    (void)hipEventRecord(ev, DevExeSpace().hip_stream());
    (void)hipStreamWaitEvent(vgd_tdox.hip_stream(), ev, 0);
    (void)hipEventDestroy(ev);
#else
    DevExeSpace().fence();   // (I^{n-1} written on the device stream)
#endif
    Kokkos::deep_copy(vgd_tdox, vgd_tdoh, vgd_tdo);
    vgd_tdoxp = true;
  } else {
    Kokkos::deep_copy(DevExeSpace(), vgd_tdoh, vgd_tdo);
  }
  vgd_tdohv = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdOneAccept
//! \brief closure_builds = 1: I^{n+1} on the line through the last two stage-1 sweeps,
//! I = Y1 + w (Y1 - Y1o), w = (t^{n+1} - t1)/(t1 - t1o), t1 = t^n + g dt, per ray and
//! cell, clipped at 0; below the ray cut -1 (as HrTdCopy); a point without Y1o holds Y1

void RadiationVet::HrTdOneAccept() {
  Mesh *pm = pmy_pack->pmesh;
  const Real t1 = pm->time + imex_sdirk2::Gamma()*pm->dt;
  const Real w = (pm->time + pm->dt - t1)/(t1 - vgd_y1t);
  auto ts = vgd_tds;
  auto yc = vgd_y1c;
  auto yo = vgd_y1o;
  auto tm = vgd_tdm;
  par_for("vet_hr_one", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0,
          ts.extent_int(1) - 1, 0, ts.extent_int(2) - 1, 0, ts.extent_int(3) - 1, 0,
          ts.extent_int(4) - 1,
  KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
    const int s = tm(m);
    if (s < 0) return;
    const Real c = yc(s,i,j,k,d), o = yo(s,i,j,k,d);
    if (c < 0.0) {ts(s,i,j,k,d) = -1.0; return;}
    const Real v = (o < 0.0) ? c : c + w*(c - o);
    ts(s,i,j,k,d) = (v > 0.0) ? v : 0.0;
  });
  vgd_tda = vgd_alpha;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdOneShift
//! \brief closure_builds = 1, an accepted step: its Y1 becomes the history (at t^n + g
//! dt), or the history is dropped (no Y1 of this step)

void RadiationVet::HrTdOneShift() {
  Mesh *pm = pmy_pack->pmesh;
  if (cln_builds != 1) return;
  if (vgd_y1st[0] == pm->time && vgd_y1st[1] == pm->dt && vgd_y1c.is_allocated()) {
    std::swap(vgd_y1c, vgd_y1o);
    vgd_y1t = pm->time + imex_sdirk2::Gamma()*pm->dt;
    vgd_y1ok = true;
  } else {
    vgd_y1ok = false;
  }
  vgd_y1st[0] = vgd_y1st[1] = -1.0;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdKeep
//! \brief after the sweep of I^n's set: a fresh run's static sweep is I^0, a stage-1
//! sweep leaves the stage vector, an accepted step's sweep (q > 0) is I^{n+1}.
//! A switched set (vgd_alpha != vgd_tda) is swept from I^n remapped onto it (HrTdRemap)

void RadiationVet::HrTdKeep() {
  Mesh *pm = pmy_pack->pmesh;
  if (vgd_tdal) vgd_tda = vgd_alpha;   // local I^0 is isotropic: any set's
  vgd_tdal = false;
  if (vgd_tdf || cln_insteady) {   // I^0
    HrTdCopy();
    vgd_tdf = false;
    vgd_tda = vgd_alpha;
    return;
  }
  if (vgd_tds1) {HrTdStage1Vec(); return;}
  if (!(vgd_tdq > 0.0)) return;
  vgd_tda = vgd_alpha;
  HrTdCopy();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdStage1Vec
//! \brief SDIRK2 rays: vgd_tdp = I^n + (1 - g)/g (Y1 - I^n), clipped at 0 (counted);
//! the stamp marks this step's stage 1

void RadiationVet::HrTdStage1Vec() {
  Mesh *pm = pmy_pack->pmesh;
  vgd_tdst[0] = pm->time;
  vgd_tdst[1] = pm->dt;
  vgd_tds2ok = false;
  if (!vgd_tds2) return;
  if (cln_builds == 1 && !cln_late) {   // this step's Y1 (HrTdOneAccept), -1 below cut
    if (!vgd_y1c.is_allocated()) {
      vgd_y1c = RayArr5D(Kokkos::view_alloc("vet_hr_y1c",
                                                     Kokkos::WithoutInitializing),
                                  vgd_tds.layout());
      vgd_y1o = RayArr5D(Kokkos::view_alloc("vet_hr_y1o",
                                                     Kokkos::WithoutInitializing),
                                  vgd_tds.layout());
    }
    auto &id1 = pm->mb_indcs;
    auto y1 = vgd_y1c;
    auto tm1 = vgd_tdm;
    auto vi1 = HrTdVi();
    auto xf1 = vgd_x1f;
    const int tc = vray_icut, n1 = id1.nx1, b0 = vgd_tdb0, is = id1.is, w = vgd_w;
    par_for("vet_hr_y1", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0,
            y1.extent_int(1) - 1, 0, id1.nx2 - 1, 0, id1.nx3 - 1, 0, vgd_n - 1,
    KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
      if (tm1(m) < 0) return;
      y1(tm1(m),i,j,k,d) = ((xf1(m) >> 3)*n1 + b0 + i >= tc) ?
                           vi1(m,d,k+w,j+w,is+b0+i) : -1.0;
    });
    vgd_y1st[0] = pm->time;
    vgd_y1st[1] = pm->dt;
  }
  vgd_tdpa = vgd_alpha;
  if (!vgd_tdp.is_allocated()) {   // written whole below
    vgd_tdp = RayArr5D(Kokkos::view_alloc("vet_hr_tds",
                                                   Kokkos::WithoutInitializing),
                                vgd_tds.layout());
  }
  const Real g = imex_sdirk2::Gamma();
  auto &id = pm->mb_indcs;
  auto ts = HrTdRemapped() ? vgd_tdx : vgd_tds;   // (I^n on the swept set)
  auto tp = vgd_tdp;
  auto tm = vgd_tdm;
  auto vi = HrTdVi();
  auto x1f_ = vgd_x1f;
  auto tdl_ = vgd_tdl;
  const int tc = vray_icut, n1 = id.nx1, b0 = vgd_tdb0, is = id.is, w = vgd_w;
  const Real f = (1.0 - g)/g;
  // the clips counted by a reduction, not one atomic address
  const int nd = vgd_n, nk3 = id.nx3, nj2 = id.nx2, ni1 = ts.extent_int(1);
  Real ncl = 0.0;
  Kokkos::parallel_reduce("vet_hr_tds1", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          static_cast<int64_t>(pmy_pack->nmb_thispack)*ni1*nj2*nk3*nd),
  KOKKOS_LAMBDA(const int64_t t, Real &c) {
    const int d = t % nd, k = (t/nd) % nk3, j = (t/(nd*nk3)) % nj2;
    const int i = (t/(static_cast<int64_t>(nd)*nk3*nj2)) % ni1;
    const int m = t/(static_cast<int64_t>(nd)*nk3*nj2*ni1), s = tm(m);
    if (s < 0) return;
    const Real in = ts(s,i,j,k,d);
    if ((x1f_(m) >> 3)*n1 + b0 + i < tc || in < 0.0) {
      tp(s,i,j,k,d) = -1.0;
      return;
    }
    Real v = in + f*(vi(m,d,k+w,j+w,is+b0+i) - in);
    if (v < 0.0) {v = 0.0; c += 1.0;}
    tp(s,i,j,k,d) = v;
  }, Kokkos::Sum<Real>(ncl));
  if (ncl > 0.0) {
    par_for("vet_hr_tds1n", DevExeSpace(), 0, 0,
            KOKKOS_LAMBDA(const int) {tdl_(0) += ncl;});
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdCopy
//! \brief the build's swept cells into I^n; -1 on stored shells below the ray cut
//! (vray_icut), where the next sweep takes S, not the arena's scratch

void RadiationVet::HrTdCopy() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto ts = vgd_tds;
  auto tm = vgd_tdm;
  auto vi = HrTdVi();
  auto x1f_ = vgd_x1f;
  const int tc = vray_icut, n1 = id.nx1, b0 = vgd_tdb0, is = id.is, w = vgd_w;
  par_for("vet_hr_tdcp", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0,
          ts.extent_int(1) - 1, 0, id.nx2 - 1, 0, id.nx3 - 1, 0, vgd_n - 1,
  KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
    if (tm(m) < 0) return;
    ts(tm(m),i,j,k,d) = ((x1f_(m) >> 3)*n1 + b0 + i >= tc) ? vi(m,d,k+w,j+w,is+b0+i)
                                                            : -1.0;
  });
  // smaller ray storage: the stored shells' band of vgd_i rounded as I^n holds them, as a
  // restart rebuilds it from the file (HrTdInit: interior from I^n, band exchanged):
  // the next sweep's lagged reads then see the same values in both
  if (!std::is_same<RayReal, Real>::value) {
    auto vb = HrTdVi();
    const int n2 = vb.extent_int(3), n3 = vb.extent_int(2), ni = ts.extent_int(1);
    par_for("vet_hr_tdrnd", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, ni - 1, 0,
            n2 - 1, 0, n3 - 1, 0, vgd_n - 1,
    KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
      if (!vb.Has(m,k,j,is+b0+i)) return;
      Real &x = vb(m,d,k,j,is+b0+i);
      x = static_cast<Real>(static_cast<RayReal>(x));
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::ScIView RadiationVet::HrTdVi
//! \brief vgd_i's interior; vet_gd_band_ring: through its compact slabs, where every
//! sweep leaves it, not the lent wide slots

RadiationVet::ScIView RadiationVet::HrTdVi() {
  ScIView v = vgd_i;
  if (v.offc.extent(0) == 0) return v;
  if (vgd_tdwi.extent_int(0) != v.c1) vgd_tdwi = DvceArray1D<int>("vet_hr_tdwi", v.c1);
  v.off = v.offc;
  v.wi = vgd_tdwi;
  return v;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdBase
//! \brief before a sweep: I^n (and the stage vector) stored from shell vgd_tdb0 = lowest
//! block cut - P (>= 0; P = ray_cut_pad, the cut the lower of the applied and wanted)
//! up, on the blocks with shells at or above their cut - P (several x1 levels: the
//! blocks wholly below it hold none, vgd_tdm -1); re-made (kept shells copied, new ones
//! -1; with vgd_tdp and vgd_tdo) when the cut moves below the base or a block's, or 2P
//! shells above

void RadiationVet::HrTdBase() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n1 = id.nx1;
  int lc = n1 - 1, ns = 0;
  bool same = vgd_tds.is_allocated();
  const std::vector<int> &hm = vgd_tdmh;
  std::vector<int> sl(nmb, -1);
  // the capacity: pad P = ray_cut_pad shells below the lower of the applied and wanted
  // cuts (a gradual cut walks inside it), dropped when 2P above (P 4: the old margins)
  const int pd = cln_rcut_pad, cc = (vray_itgt >= 0) ? std::min(vray_icut, vray_itgt)
                                                      : vray_icut;
  for (int m = 0; m < nmb; ++m) {
    const int c = std::max(cc - vgd_x1lv[m]*n1, 0);
    if (c - pd < n1) {
      sl[m] = ns++;
      lc = std::min(lc, c);
    }
    // a block wholly 2P shells or more above its cut - P is dropped at the next re-make
    same = same && (sl[m] < 0 ? hm[m] < 0 || c - pd < n1 + 2*pd : hm[m] >= 0);
  }
  int bn = std::max(lc - pd, 0);
  const int bo = vgd_tdb0;
  // a restart's first base: the file's where the straight run would have kept it (the
  // base is sticky; it bounds the shells I^n and I^{n-1} hold)
  if (vgd_tdb0_rst >= 0 && !vgd_tds.is_allocated() && lc >= vgd_tdb0_rst &&
      bn <= vgd_tdb0_rst + 2*pd) {
    bn = vgd_tdb0_rst;
  }
  vgd_tdb0_rst = -1;
  if (same && lc >= bo && bn <= bo + 2*pd) return;
  if (global_variable::my_rank == 0 && cln_verbose > 0 && vgd_tds.is_allocated()) {
    std::cout << "CLEAN ray TD re-make cycle " << pmy_pack->pmesh->ncycle << " base "
              << bo << " -> " << bn << " (cut " << vray_icut << ", want " << vray_itgt
              << ")" << std::endl;
  }
  HrTdOldSync();
  DvceArray1D<int> tm("vet_hr_tdm", nmb);
  Kokkos::deep_copy(tm, HostArray1D<int>(sl.data(), nmb));
  auto om = vgd_tdm;
  // closure_one = late: the BDF2 history I^{n-1} (vgd_tdo) too, read in ts's layout by
  // HrTdBdfVec (a dt_retry or stage-fallback redo after a re-make reads it again); held
  // on the host only (vgd_tdoh), it is re-made there and stays there
  // Each device array goes through pinned host memory, its old storage freed before the
  // new is allocated (a cut jump grows them: the old and new sets together overflowed
  // the device, c425); the kernel reads the pinned copy (device-accessible)
  using HPin = Kokkos::View<RayReal*****, LayoutWrapper, Kokkos::SharedHostPinnedSpace>;
  const bool oh = !vgd_tdo.is_allocated() && vgd_tdohv;
  HPin hold;
  for (RayArr5D *a : {&vgd_tds, &vgd_tdp, &vgd_tdo}) {
    // SDIRK2 rays: the stage vector only while it is live (HrTdStage1Vec)
    if (a != &vgd_tds && !a->is_allocated()) continue;
    const bool keep = a->is_allocated();
    if (keep) {
      bool same = true;
      for (int r = 0; r < 5; ++r) same = same && hold.extent(r) == a->extent(r);
      if (!same) {
        hold = HPin();
        hold = HPin(Kokkos::view_alloc("vet_hr_tdbh", Kokkos::WithoutInitializing),
                    a->layout());
      }
      Kokkos::deep_copy(hold, *a);
      *a = RayArr5D();   // (no other handle holds it: not a dt_retry member)
    }
    RayArr5D nw("vet_hr_tds", ns, n1 - bn, id.nx2, id.nx3, vgd_n);
    auto o = hold;
    par_for("vet_hr_tdbase", DevExeSpace(), 0, nmb - 1, 0, n1 - bn - 1, 0, id.nx2 - 1, 0,
            id.nx3 - 1, 0, vgd_n - 1,
    KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
      if (tm(m) < 0) return;
      const int io = i + bn - bo;
      nw(tm(m),i,j,k,d) = (keep && io >= 0 && om(m) >= 0) ?
                           Real(o(om(m),io,j,k,d)) : -1.0;
    });
    Kokkos::fence();   // (hold is reused by the next array)
    *a = nw;
  }
  hold = HPin();
  if (oh) {   // I^{n-1} on the host: re-made there
    HPin nh(Kokkos::view_alloc("vet_hr_tdoh", Kokkos::WithoutInitializing), ns, n1 - bn,
            id.nx2, id.nx3, vgd_n);
    auto o = vgd_tdoh;
    par_for("vet_hr_tdbaseh", DevExeSpace(), 0, nmb - 1, 0, n1 - bn - 1, 0, id.nx2 - 1, 0,
            id.nx3 - 1, 0, vgd_n - 1,
    KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
      if (tm(m) < 0) return;
      const int io = i + bn - bo;
      nh(tm(m),i,j,k,d) = (io >= 0 && om(m) >= 0) ? Real(o(om(m),io,j,k,d)) : -1.0;
    });
    Kokkos::fence();
    vgd_tdoh = nh;
  } else {
    vgd_tdohv = false;   // (its host copy, if any, is in the old layout)
  }
  vgd_tdm = tm;
  vgd_tdmh = sl;
  vgd_tdb0 = bn;
  if (pin_rcut_ != nullptr) pin_rcut_->SetInteger("rad_vet", "ray_td_base", bn);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdRst
//! \brief the restart channels, cell-sized (-1 off the stored shells): I^n (vgd_tds),
//! then iw's E^n and I^n's set. mb >= 0 (dump writer, HrTdRstTo): MeshBlock mb's
//! channels c0 .. c0 + nc - 1 alone

void RadiationVet::HrTdRst(const int mb, const int c0, const int nc) {
  if (!vgd_tds.is_allocated()) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int js = id.js, ks = id.ks, b0 = id.is + vgd_tdb0;
  const int na = HrTdNch() - 1;   // last: iw's E^n, vgd_tda
  const int m0 = (mb < 0) ? 0 : mb, q0 = (mb < 0) ? 0 : c0, nq = (mb < 0) ? na + 1 : nc;
  const int nr0 = (mb < 0) ? nmb : 1;
  if (vgd_tdr.extent_int(0) != nr0 || vgd_tdr.extent_int(1) != nq) {   // (dump: kept)
    RV_REALLOC(vgd_tdr, nr0, nq, u0.extent_int(2), u0.extent_int(3),
                    u0.extent_int(4));
  }
  Kokkos::deep_copy(DevExeSpace(), vgd_tdr, -1.0);
  auto vr = vgd_tdr;
  auto ts = vgd_tds;
  auto tm = vgd_tdm;
  const Real da = vgd_tda;
  auto iw_ = iw;
  // closure_one = late: I^{n-1} (channels o + n ..) and its time (o + 2n; -1e300: none)
  const bool lo = cln_late, lok = cln_late && vgd_tdook && HrTdOldHave();
  if (lok) HrTdOldDev();
  const int nm = 2*n;   // (no ring top-shell slots since ROTFIX2)
  const Real lt = lok ? vgd_tdot : -1.0e300, la = lok ? vgd_tdoa : -1.0e300;
  const bool ra = lo && ScRotOn();   // (the set of I^{n-1}, channel 2n + 1)
  auto to = vgd_tdo;
  par_for("vet_hr_tdrw", DevExeSpace(), 0, vr.extent_int(0) - 1, 0,
          u0.extent_int(2) - 1, 0, u0.extent_int(3) - 1, 0, u0.extent_int(4) - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (na - 1 >= q0 && na - 1 < q0 + nq)
      vr(m,na-1-q0,k,j,i) = iw_(m+m0,VET_IW_EN,k,j,i);
    if (na >= q0 && na < q0 + nq) vr(m,na-q0,k,j,i) = da;
    if (lo && nm >= q0 && nm < q0 + nq) vr(m,nm-q0,k,j,i) = lt;
    if (ra && nm + 1 >= q0 && nm + 1 < q0 + nq) vr(m,nm+1-q0,k,j,i) = la;
  });
  par_for("vet_hr_tdr", DevExeSpace(), 0, vr.extent_int(0) - 1, 0,
          ts.extent_int(1) - 1, 0, id.nx2 - 1, 0, id.nx3 - 1, 0, nq - 1,
  KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int q) {
    const int c = q + q0, ms = tm(m + m0);
    if (c >= 0 && c < n && ms >= 0) vr(m,q,k+ks,j+js,i+b0) = ts(ms,i,j,k,c);
    if (lok && c >= n && c < 2*n && ms >= 0) vr(m,q,k+ks,j+js,i+b0) = to(ms,i,j,k,c-n);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdRemapTable
//! \brief the table of I^n's remap from set ka onto set kb (vgd_rmt), host-made from the
//! two keys alone (bitwise on every rank and restart). Structured, when the sets are
//! turns of one base about one axis (z: sp product sets; x1: the slab; x3: its 2-D
//! ring): direction e of kb takes the two ka directions of its row (equal axis
//! component) bracketing its azimuth, linear in the azimuth (a uniform row keeps E
//! exactly). General (3-D turns: the cubed sphere): the Delaunay facet of set ka (a hull
//! face of its points) that holds e, barycentric weights in the plane tangent at e
//! (gnomonic: sum w = 1, an isotropic I stays exact; linear functions of n to O(h^2)),
//! E then rescaled per cell (HrTdRemap). The first table's error on a smooth I(n) is
//! printed (rank 0)

void RadiationVet::HrTdRemapTable(const Real ka, const Real kb) {
  const int n = vgd_n;
  if (vgd_rmt.extent_int(0) == n && ka == vgd_rmka && kb == vgd_rmkb) return;
  if (vgd_slab == 1) ScSlabSetOf(ka);   // (a restart: I^n's set made from its key)
  const std::vector<double> da = ScRotate(ka), db = ScRotate(kb);
  std::vector<double> t(8*n, 0.0);
  auto rows = [&](const int ax) {
    const int c1 = (ax + 1) % 3, c2 = (ax + 2) % 3;
    const double tp = 2.0*M_PI;
    for (int e = 0; e < n; ++e) {
      const double pe = std::atan2(db[4*e+c2], db[4*e+c1]);
      int lo = -1, hi = -1, nr = 0;
      double dlo = 1.0e30, dhi = 1.0e30;
      for (int q = 0; q < n; ++q) {
        if (std::abs(da[4*q+ax] - db[4*e+ax]) > 1.0e-9) continue;
        ++nr;
        double dp = pe - std::atan2(da[4*q+c2], da[4*q+c1]);
        dp -= tp*std::floor(dp/tp);   // [0, 2 pi): q below e
        if (dp < dlo) {dlo = dp; lo = q;}
        if (tp - dp < dhi) {dhi = tp - dp; hi = q;}
      }
      if (lo < 0) return false;
      double wl = (dlo + dhi > 0.0) ? dhi/(dlo + dhi) : 1.0;
      if (nr == 1 || dlo < 1.0e-12) {hi = lo; wl = 1.0;}
      t[8*e] = lo;
      t[8*e+1] = hi;
      t[8*e+2] = lo;
      t[8*e+3] = wl;
      t[8*e+4] = 1.0 - wl;
      t[8*e+5] = 0.0;
    }
    return true;
  };
  bool str = false;
  for (int ax : {2, 0, 1}) {
    if (vgd_rot3 || str) break;
    str = rows(ax);
  }
  int nfb = 0;
  if (!str) {
    std::vector<int> o(n);
    for (int e = 0; e < n; ++e) {
      const double *x = &db[4*e];
      auto dot = [&](const int q) {
        return da[4*q]*x[0] + da[4*q+1]*x[1] + da[4*q+2]*x[2];
      };
      for (int q = 0; q < n; ++q) o[q] = q;
      std::stable_sort(o.begin(), o.end(),
                       [&](const int p, const int q) {return dot(p) > dot(q);});
      bool got = false;
      for (int kk : {10, 24}) {
        const int k = std::min(kk, n);
        for (int i0 = 0; i0 < k && !got; ++i0) {
          for (int i1 = i0 + 1; i1 < k && !got; ++i1) {
            for (int i2 = i1 + 1; i2 < k && !got; ++i2) {
              const int v[3] = {o[i0], o[i1], o[i2]};
              const double *A = &da[4*v[0]], *B = &da[4*v[1]], *C = &da[4*v[2]];
              double u[3], w[3], nn[3];
              for (int c = 0; c < 3; ++c) {u[c] = B[c] - A[c]; w[c] = C[c] - A[c];}
              nn[0] = u[1]*w[2] - u[2]*w[1];
              nn[1] = u[2]*w[0] - u[0]*w[2];
              nn[2] = u[0]*w[1] - u[1]*w[0];
              double h = nn[0]*A[0] + nn[1]*A[1] + nn[2]*A[2];
              if (std::abs(h) < 1.0e-14) continue;
              if (h < 0.0) {for (double &c : nn) c = -c; h = -h;}
              bool face = true;   // a hull face: no direction outside its plane
              for (int q = 0; q < n && face; ++q) {
                face = nn[0]*da[4*q] + nn[1]*da[4*q+1] + nn[2]*da[4*q+2] <=
                       h*(1.0 + 1.0e-10);
              }
              if (!face) continue;
              // gnomonic barycentric: p_i = a_i/(a_i . e), sum w p_i = e
              double p[3][3];
              bool fr = true;
              for (int r = 0; r < 3; ++r) {
                const double *a = &da[4*v[r]];
                const double ae = a[0]*x[0] + a[1]*x[1] + a[2]*x[2];
                if (!(ae > 1.0e-12)) fr = false;
                for (int c = 0; c < 3; ++c) p[r][c] = a[c]/ae;
              }
              if (!fr) continue;
              auto det = [](const double a[3], const double b[3], const double c[3]) {
                return a[0]*(b[1]*c[2] - b[2]*c[1]) - a[1]*(b[0]*c[2] - b[2]*c[0]) +
                       a[2]*(b[0]*c[1] - b[1]*c[0]);
              };
              const double dd = det(p[0], p[1], p[2]);
              if (std::abs(dd) < 1.0e-300) continue;
              double wb[3] = {det(x, p[1], p[2])/dd, det(p[0], x, p[2])/dd,
                              det(p[0], p[1], x)/dd};
              if (wb[0] < -1.0e-10 || wb[1] < -1.0e-10 || wb[2] < -1.0e-10) continue;
              double sw = 0.0;
              for (double &c : wb) {c = std::max(c, 0.0); sw += c;}
              for (int r = 0; r < 3; ++r) {
                t[8*e+r] = v[r];
                t[8*e+3+r] = wb[r]/sw;
              }
              got = true;
            }
          }
        }
        if (got) break;
      }
      if (!got) {   // (none found: the nearest direction)
        ++nfb;
        t[8*e] = t[8*e+1] = t[8*e+2] = o[0];
        t[8*e+3] = 1.0;
        t[8*e+4] = t[8*e+5] = 0.0;
      }
    }
  }
  for (int e = 0; e < n; ++e) {
    t[8*e+6] = da[4*e+3];
    t[8*e+7] = db[4*e+3];
  }
  if (!vgd_rmtest && global_variable::my_rank == 0) {   // a smooth I(n), once
    vgd_rmtest = true;
    auto f = [](const double *x) {
      return 1.0 + 0.5*(0.6*x[0] - 0.48*x[1] + 0.64*x[2]) + 0.25*(x[0]*x[0] - x[1]*x[1]);
    };
    double em = 0.0, ea = 0.0, eb = 0.0, fa[3] = {0, 0, 0}, fb[3] = {0, 0, 0};
    std::vector<double> g(n);
    for (int e = 0; e < n; ++e) {
      g[e] = 0.0;
      for (int r = 0; r < 3; ++r) g[e] += t[8*e+3+r]*f(&da[4*static_cast<int>(t[8*e+r])]);
      ea += da[4*e+3]*f(&da[4*e]);
      eb += db[4*e+3]*g[e];
    }
    const double sc = str ? 1.0 : ea/eb;
    for (int e = 0; e < n; ++e) {
      em = std::max(em, std::abs(sc*g[e] - f(&db[4*e])));
      for (int c = 0; c < 3; ++c) {
        fa[c] += da[4*e+3]*f(&da[4*e])*da[4*e+c];
        fb[c] += db[4*e+3]*sc*g[e]*db[4*e+c];
      }
    }
    std::cout << "<rad_vet> I^n remap ("
              << (str ? "structured, rows" : "spherical barycentric")
              << ") of I(n) = 1 + 0.5 n.a + 0.25 (nx^2 - ny^2), "
              << ka << " -> " << kb << ": max |error| " << em << ", E error "
              << std::abs(sc*eb - ea)/ea << ", |F_b - F_a|/E "
              << std::sqrt((fb[0] - fa[0])*(fb[0] - fa[0]) + (fb[1] - fa[1])*(fb[1] -
                           fa[1]) + (fb[2] - fa[2])*(fb[2] - fa[2]))/ea
              << ", nearest-direction fallbacks " << nfb << std::endl;
  }
  DvceArray2D<Real> d("vet_hr_rmt", n, 8);
  auto h = Kokkos::create_mirror_view(d);
  for (int q = 0; q < 8*n; ++q) h(q/8, q%8) = static_cast<Real>(t[q]);
  Kokkos::deep_copy(d, h);
  vgd_rmt = d;
  vgd_rmka = ka;
  vgd_rmkb = kb;
  vgd_rmgen = !str;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdRemap
//! \brief before a sweep (ScSweepPost): a rotating set's build in a set other than I^n's
//! (the first step of a block, each of its builds, retries and a restart's redo
//! included) reads I^n remapped onto it (vgd_tdx; I^n itself is untouched until the
//! step is accepted, so a dt_retry or a restart redoes the same remap). A point where a
//! used direction was not swept (-1) stays -1 (S); the general form's E rescaled to I^n's

void RadiationVet::HrTdRemap() {
  if (!ScRotOn() || !vgd_tds.is_allocated() || vgd_tdf || vgd_tdal ||
      vgd_alpha == vgd_tda) {
    vgd_tdx = RayArr5D();
    return;
  }
  HrTdRemapTable(vgd_tda, vgd_alpha);
  auto r = vgd_rmt;
  auto ts = vgd_tds;
  if (!vgd_tdx.is_allocated() || vgd_tdx.span() != ts.span()) {
    vgd_tdx = RayArr5D(Kokkos::view_alloc("vet_hr_tdx", Kokkos::WithoutInitializing),
                       ts.layout());
  }
  auto tx = vgd_tdx;
  const int n = vgd_n;
  const bool gen = vgd_rmgen;
  par_for("vet_hr_tdx", DevExeSpace(), 0, ts.extent_int(0) - 1, 0, ts.extent_int(1) - 1,
          0, ts.extent_int(2) - 1, 0, ts.extent_int(3) - 1,
  KOKKOS_LAMBDA(const int s, const int i, const int j, const int k) {
    bool all = true;
    Real ea = 0.0, eb = 0.0;
    for (int d = 0; d < n; ++d) {
      Real v = 0.0;
      for (int c = 0; c < 3 && v >= 0.0; ++c) {
        const Real w = r(d,3+c);
        if (w == 0.0) continue;
        const Real g = ts(s,i,j,k,static_cast<int>(r(d,c)));
        v = (g < 0.0) ? -1.0 : v + w*g;
      }
      tx(s,i,j,k,d) = v;
      const Real g = ts(s,i,j,k,d);
      all = all && v >= 0.0 && g >= 0.0;
      ea += r(d,6)*g;
      eb += r(d,7)*v;
    }
    if (gen && all && eb > 0.0) {
      const Real f = ea/eb;
      for (int d = 0; d < n; ++d) tx(s,i,j,k,d) *= f;
    }
  });
  vgd_tdxs = vgd_tda;
  vgd_tdxa = vgd_alpha;
}

}  // namespace radvet
