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
#include <utility>
#include <vector>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "eos/eos.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "utils/imex_sdirk2.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdStart
//! \brief before a ray build: the backward-Euler step weights. The ray state I^n
//! (vgd_tds, stored shells only, outside the mem_arena) is made once by HrTdInit

void RadiationVet::HrTdStart() {
  Mesh *pm = pmy_pack->pmesh;
  // I^n is made at the first sweep, once the ray cut is known (HrTdInit, ScSweepPost)
  if (!vgd_tds.is_allocated()) vgd_tdf = !vgd_tdloc && vgd_tdr.extent_int(0) == 0;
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
  const bool rf = vgd_tdr.extent_int(0) == nmb && o >= 0;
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
  auto vr = vgd_tdr;
  auto u0_ = u0;
  const bool loc = !rf && vgd_tdloc;
  if (rf || loc) {   // a restart's file, or local: I^0_d = max(E, 0) of the cell
    par_for("vet_hr_tdi", DevExeSpace(), 0, nmb - 1, 0, ts.extent_int(1) - 1, 0,
            id.nx2 - 1, 0, id.nx3 - 1, 0, n - 1,
    KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
      if (tm(m) < 0) return;
      ts(tm(m),i,j,k,d) = loc ? fmax(u0_(m,VET_E,k+ks,j+js,i+b0), 0.0)
                              : vr(m,o+d,k+ks,j+js,i+b0);
    });
  }
  vgd_tdal = loc;   // (isotropic: the set of the build that keeps it, HrTdKeep)
  // a restart: the sweep's lagged reads (slab) and a reflecting top's cln_top
  // (ScTopMirror) as after the build the file holds: the swept shells of I^n, the band
  // exchanged shell by shell, both passes
  if (rf) {   // I^n's set and iw's E^n, the last two channels
    Kokkos::deep_copy(vgd_tda,
                      Kokkos::subview(vgd_tdr, 0, vgd_tdr.extent_int(1) - 1, ks, js,
                                      id.is));
  }
  // closure_one = late: the file's BDF2 history I^{n-1} and its time (HrTdRst)
  vgd_tdook = false;
  if (rf && cln_late && vgd_tdr.extent_int(1) - o == HrTdNch()) {
    Real lt = -1.0e300;
    Kokkos::deep_copy(lt, Kokkos::subview(vgd_tdr, 0, o + 2*n, ks, js, id.is));
    if (lt > -1.0e299) {
      if (!vgd_tdo.is_allocated()) {
        vgd_tdo = DvceArray5D<Real>(Kokkos::view_alloc("vet_hr_tdo",
                                                       Kokkos::WithoutInitializing),
                                    ts.layout());
      }
      auto to = vgd_tdo;
      par_for("vet_hr_tdio", DevExeSpace(), 0, nmb - 1, 0, ts.extent_int(1) - 1, 0,
              id.nx2 - 1, 0, id.nx3 - 1, 0, n - 1,
      KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
        if (tm(m) < 0) return;
        to(tm(m),i,j,k,d) = vr(m,o+n+d,k+ks,j+js,i+b0);
      });
      vgd_tdot = lt;
      vgd_tdook = true;
    }
  }
  if (rf) {
    auto vi = HrTdVi();
    par_for("vet_hr_tdvi", DevExeSpace(), 0, nmb - 1, 0, ts.extent_int(1) - 1, 0,
            id.nx2 - 1, 0, id.nx3 - 1, 0, n - 1,
    KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
      vi(m,d,k+w,j+w,i+b0) = (tm(m) >= 0) ? ts(tm(m),i,j,k,d) : -1.0;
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
  if (rf && o > 0) {   // the file's cln_top, both slots
    Kokkos::realloc(cln_top, nmb, o, cln_s.extent_int(2), cln_s.extent_int(3),
                    cln_s.extent_int(4));
    Kokkos::deep_copy(cln_top, Kokkos::subview(vgd_tdr, Kokkos::ALL, std::make_pair(0, o),
                                               Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  } else if (rf && cln_scmem) {
    if (HrTdNtop() > 0 && global_variable::my_rank == 0) {
      std::cout << "<rad_vet> NOTE hrflux_rays_td: the restart file has no ring top-shell "
                << "slots (cln_top): rebuilt from I^n, the next set's not as the run's"
                << std::endl;
    }
    ScTopCopy();
  }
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
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdRedo
//! \brief a redo of a restart's first step (dt_retry, stage fallback): the checkpoints
//! precede its load, so cln_top and vgd_tda are the file's again (HrTdInit). A file
//! without I^n: the discarded attempt's I^0 goes, so the redo's first build makes it
//! again and takes the same closure (kept, the build would read I^0's moments instead)

void RadiationVet::HrTdRedo() {
  if (vgd_tdrcyc == -2 - pmy_pack->pmesh->ncycle) {
    vgd_tds = DvceArray5D<Real>();
    vgd_tdp = DvceArray5D<Real>();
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
  if (s2) std::swap(vgd_tds, vgd_tdp);
  // closure_one = late: I^n (vgd_tdp after a stage-2 sweep) is the next BDF2 history
  if (cln_late) {
    vgd_tdook = done;
    if (done) {
      std::swap(vgd_tdp, vgd_tdo);
      vgd_tdot = pm->time;
    }
  }
  // SDIRK2 rays: vgd_tdp is dead here (HrTdStage1Vec makes it again), so the dump and
  // the builds hold one array
  vgd_tdp = DvceArray5D<Real>();
  if (done) {
    cln_havec = false;
  } else if (one) {
    HrTdOneAccept();
    cln_havec = false;
  } else if (sd) {
    vgd_tdnm = !cln_ring;   // the next stage closure rewrites cln_s (ClosureExtrap)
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
  // a ring reset in the accept build: the sets before it are no line base (the next
  // stage 1 builds t^n's, stage 2 holds)
  if (cln_rjump) cln_have_n = cln_have_c = false;
  cln_rjump = false;
  vgd_tdrcyc = -1;
  vgd_tdrtop = DvceArray5D<Real>();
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
//! stage-2 closure is ClosureExtrap's line through two stage-1 sets (its usec), no ring,
//! and the set of I^n is the current one (a rotated set is swept steady)

bool RadiationVet::HrTdOneReady() const {
  const Mesh *pm = pmy_pack->pmesh;
  const Real time = pm->time;
  return cln_builds == 1 && !cln_late && !cln_ring && vgd_tds2 && vgd_y1ok &&
         vgd_y1st[0] == time && vgd_y1st[1] == pm->dt && vgd_y1t < time &&
         vgd_alpha == vgd_tda && cln_have_c && !cln_cand_be && cln_have_n &&
         cln_tn < time && cln_tm > cln_tn && vgd_y1c.is_allocated() &&
         vgd_y1o.is_allocated();
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::HrTdLateReady
//! \brief closure_one = late, stage 1: no sweep. Its closure is ClosureExtrap's line
//! through two t^{n+1} sets (cln_used1), the BDF2 history I^{n-1} is valid and earlier,
//! no ring, the set of I^n is the current one

bool RadiationVet::HrTdLateReady() const {
  const Mesh *pm = pmy_pack->pmesh;
  return cln_late && !cln_ring && vgd_tds2 && cln_used1 && vgd_tdook &&
         vgd_tdot < pm->time && vgd_alpha == vgd_tda && vgd_tdo.is_allocated() &&
         vgd_tds.is_allocated();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdLatePrep
//! \brief closure_one = late, a restart's first stage 1 with a file that holds I^n and
//! I^{n-1}: the rays' layout, tables and cut, and I^n, I^{n-1} from the file without a
//! sweep (as ScBuild's start and ScSweepPost's HrTdInit), so the step takes the one
//! build as the straight run does

void RadiationVet::HrTdLatePrep() {
  if (!cln_late || cln_ring || vgd_tds.is_allocated()) return;
  const int o = HrTdOff();
  if (vgd_tdr.extent_int(0) != pmy_pack->nmb_thispack || o < 0 ||
      vgd_tdr.extent_int(1) - o != HrTdNch()) return;
  if (!vgd_on && vgd_slab < 0) ScSlabSelect();
  if (!vray_ready) VetRayInit();
  const Real al = (vgd_slab == 1) ? ScSlabKey(RotBlock(pmy_pack->pmesh->ncycle))
                                  : RotAngle(pmy_pack->pmesh->ncycle);
  if (al != vgd_alpha) ScTables(al);
  vgd_cur = DevExeSpace();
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
  if (!vgd_tdp.is_allocated()) {
    vgd_tdp = DvceArray5D<Real>(Kokkos::view_alloc("vet_hr_tds",
                                                   Kokkos::WithoutInitializing),
                                vgd_tds.layout());
  }
  auto ts = vgd_tds;
  auto tp = vgd_tdp;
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
  vgd_tdq = a0/(c_light*pm->dt);
  vgd_tdst[0] = pm->time;
  vgd_tdst[1] = pm->dt;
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
//! A rotated set (vgd_alpha != vgd_tda) is swept steady (ScTd): I^n follows the set as
//! its static sweep, BDF2 takes backward Euler next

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
      vgd_y1c = DvceArray5D<Real>(Kokkos::view_alloc("vet_hr_y1c",
                                                     Kokkos::WithoutInitializing),
                                  vgd_tds.layout());
      vgd_y1o = DvceArray5D<Real>(Kokkos::view_alloc("vet_hr_y1o",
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
  if (!vgd_tdp.is_allocated()) {   // written whole below
    vgd_tdp = DvceArray5D<Real>(Kokkos::view_alloc("vet_hr_tds",
                                                   Kokkos::WithoutInitializing),
                                vgd_tds.layout());
  }
  const Real g = imex_sdirk2::Gamma();
  auto &id = pm->mb_indcs;
  auto ts = vgd_tds;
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
//! block cut - 4 (>= 0) up, on the blocks with shells at or above their cut - 4 (several
//! x1 levels: the blocks wholly below it hold none, vgd_tdm -1); re-made (kept shells
//! copied, new ones -1) when the cut moves below the base or a block's, or 8 shells above

void RadiationVet::HrTdBase() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n1 = id.nx1;
  int lc = n1 - 1, ns = 0;
  bool same = vgd_tds.is_allocated();
  const std::vector<int> &hm = vgd_tdmh;
  std::vector<int> sl(nmb, -1);
  for (int m = 0; m < nmb; ++m) {
    const int c = std::max(vray_icut - vgd_x1lv[m]*n1, 0);
    if (c - 4 < n1) {
      sl[m] = ns++;
      lc = std::min(lc, c);
    }
    // a block wholly 8 shells or more above its cut - 4 is dropped at the next re-make
    same = same && (sl[m] < 0 ? hm[m] < 0 || c - 4 < n1 + 8 : hm[m] >= 0);
  }
  const int bn = std::max(lc - 4, 0), bo = vgd_tdb0;
  if (same && lc >= bo && bn <= bo + 8) return;
  DvceArray1D<int> tm("vet_hr_tdm", nmb);
  Kokkos::deep_copy(tm, HostArray1D<int>(sl.data(), nmb));
  auto om = vgd_tdm;
  for (DvceArray5D<Real> *a : {&vgd_tds, &vgd_tdp}) {
    // SDIRK2 rays: the stage vector only while it is live (HrTdStage1Vec)
    if (a == &vgd_tdp && !a->is_allocated()) continue;
    DvceArray5D<Real> nw("vet_hr_tds", ns, n1 - bn, id.nx2, id.nx3, vgd_n);
    auto o = *a;
    const bool keep = a->is_allocated();
    par_for("vet_hr_tdbase", DevExeSpace(), 0, nmb - 1, 0, n1 - bn - 1, 0, id.nx2 - 1, 0,
            id.nx3 - 1, 0, vgd_n - 1,
    KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
      if (tm(m) < 0) return;
      const int io = i + bn - bo;
      nw(tm(m),i,j,k,d) = (keep && io >= 0 && om(m) >= 0) ? o(om(m),io,j,k,d) : -1.0;
    });
    *a = nw;
  }
  vgd_tdm = tm;
  vgd_tdmh = sl;
  vgd_tdb0 = bn;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdRst
//! \brief the restart channels, cell-sized (-1 off the stored shells): a rotating ring's
//! cln_top (HrTdNtop), I^n (vgd_tds), then iw's E^n and I^n's set. mb >= 0 (dump writer, HrTdRstTo): MeshBlock mb's
//! channels c0 .. c0 + nc - 1 alone

void RadiationVet::HrTdRst(const int mb, const int c0, const int nc) {
  if (!vgd_tds.is_allocated()) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int js = id.js, ks = id.ks, b0 = id.is + vgd_tdb0;
  const int o = HrTdNtop(), na = o + HrTdNch() - 1;   // last: iw's E^n, vgd_tda
  const int m0 = (mb < 0) ? 0 : mb, q0 = (mb < 0) ? 0 : c0, nq = (mb < 0) ? na + 1 : nc;
  const int nr0 = (mb < 0) ? nmb : 1;
  if (vgd_tdr.extent_int(0) != nr0 || vgd_tdr.extent_int(1) != nq) {   // (dump: kept)
    Kokkos::realloc(vgd_tdr, nr0, nq, u0.extent_int(2), u0.extent_int(3),
                    u0.extent_int(4));
  }
  Kokkos::deep_copy(DevExeSpace(), vgd_tdr, -1.0);
  auto vr = vgd_tdr;
  auto ts = vgd_tds;
  auto tm = vgd_tdm;
  const Real da = vgd_tda;
  auto iw_ = iw;
  // closure_one = late: I^{n-1} (channels o + n ..) and its time (o + 2n; -1e300: none)
  const bool lo = cln_late, lok = cln_late && vgd_tdook && vgd_tdo.is_allocated();
  const int nm = o + 2*n;
  const Real lt = lok ? vgd_tdot : -1.0e300;
  auto to = vgd_tdo;
  par_for("vet_hr_tdrw", DevExeSpace(), 0, vr.extent_int(0) - 1, 0,
          u0.extent_int(2) - 1, 0, u0.extent_int(3) - 1, 0, u0.extent_int(4) - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (na - 1 >= q0 && na - 1 < q0 + nq)
      vr(m,na-1-q0,k,j,i) = iw_(m+m0,VET_IW_EN,k,j,i);
    if (na >= q0 && na < q0 + nq) vr(m,na-q0,k,j,i) = da;
    if (lo && nm >= q0 && nm < q0 + nq) vr(m,nm-q0,k,j,i) = lt;
  });
  par_for("vet_hr_tdr", DevExeSpace(), 0, vr.extent_int(0) - 1, 0,
          ts.extent_int(1) - 1, 0, id.nx2 - 1, 0, id.nx3 - 1, 0, nq - 1,
  KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int q) {
    const int c = q + q0 - o, ms = tm(m + m0);
    if (c >= 0 && c < n && ms >= 0) vr(m,q,k+ks,j+js,i+b0) = ts(ms,i,j,k,c);
    if (lok && c >= n && c < 2*n && ms >= 0) vr(m,q,k+ks,j+js,i+b0) = to(ms,i,j,k,c-n);
  });
  const int hi = std::min(o, q0 + nq), nv = vr.extent_int(0);   // cln_top's slots
  if (q0 < hi && cln_top.extent_int(1) == o) {
    Kokkos::deep_copy(DevExeSpace(),
                      Kokkos::subview(vr, Kokkos::ALL, std::make_pair(0, hi - q0),
                                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL),
                      Kokkos::subview(cln_top, std::make_pair(m0, m0 + nv),
                                      std::make_pair(q0, hi), Kokkos::ALL, Kokkos::ALL,
                                      Kokkos::ALL));
  }
}

}  // namespace radvet
