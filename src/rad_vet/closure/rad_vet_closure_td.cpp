//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure_td.cpp
//! \brief the time-dependent ray state: I^n made at the first sweep, kept at an accepted
//! step, the SDIRK2 stage vector, its restart channels (HrTd*).
//!
//!  called from: rad_vet_closure.cpp, rad_vet_closure_trace.cpp, rad_vet_passes.cpp,
//!  driver/dt_retry.cpp (JudgeEndGas) and others
//!  calls into: rays/lc_lag.cpp, rad_vet_closure.cpp, rays/ray_source.cpp,
//!  rad_vet_closure_trace.cpp (RayBuild) and others

#include <math.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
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
//! \brief before a ray build: the backward-Euler step weights. The old light (vgd_tds) is
//! made once, by LcTdInit

void RadiationVet::HrTdStart() {
  // the old light is made at the first build, once the ray cut is known (RayCompute)
  if (!vgd_tds.is_allocated()) {
    vgd_tdf = vgd_tdrh.extent_int(0) == 0;
  }
  // a build that is not an accepted step's, once I^n exists: the moments of I^n itself
  // (tdq < 0; TraceRays resets it)
  if (!(vgd_tdq > 0.0) && !vgd_tdf && !cln_insteady) vgd_tdq = -1.0;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdRedo
//! \brief a redo of a restart's first step (dt_retry, stage fallback): the checkpoints
//! precede its load, so I^{n-1}'s flags (vgd_tdook, vgd_tdot; vgd_tdo is
//! kept) are the file's again (LcTdInit): else the redo ran without the one build's BDF2
//! history (cs moving gas, a retried first step: restart 3e5). Without light in the file:
//! the discarded try's I^0 goes, so that the redo's first build makes it again and takes
//! the same closure (kept, the build would read I^0's moments instead)

void RadiationVet::HrTdRedo() {
  if (lc_old != 0 && cln_poisonon) {LcTdPoison();}
  if (vgd_tdrcyc == -2 - pmy_pack->pmesh->ncycle) {
    vgd_tds = RayArr5D();
    vgd_tdp = RayArr5D();
    return;
  }
  if (vgd_tdrcyc != pmy_pack->pmesh->ncycle) return;
  vgd_tdook = vgd_tdrok;
  vgd_tdot = vgd_tdrot;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdAccept
//! \brief an accepted step (after the dt_retry check, so a discarded attempt keeps I^n):
//! the rays' backward-Euler (or SDIRK2 stage-2) step from I^n; vgd_tds is then I^{n+1}

void RadiationVet::HrTdAccept() {
  if (cln_loc) return;   // (no rays)
  if (cln_redo_n == -2) {cln_redo_n = -1; return;}   // ClosureRedo made this step's sweep
  Mesh *pm = pmy_pack->pmesh;
  // hrflux_rays_td_sdirk2: stage 2 from this step's stage-1 vector, else backward Euler;
  // an sdirk2 step's closure sets are the stage-1 ones (ClosureIterate): the rays only
  // advance; a backward-Euler step's build is the t^{n+1} set
  const bool sd = vgd_tds2ok && vgd_tdst[0] == pm->time && vgd_tdst[1] == pm->dt;
  const bool s2 = sd && vgd_tds2;
  // stage 2 swept the rays (HrTdStage2Ok): its I^{n+1}, in vgd_tdp, is the step's
  const bool done = s2 && vgd_td2st[0] == pm->time && vgd_td2st[1] == pm->dt;
  vgd_td2st[0] = vgd_td2st[1] = -1.0;
  vgd_tdq = 1.0/(c_light*pm->dt*(s2 ? imex_sdirk2::Gamma() : 1.0));
  if (cln_feedback && vray_ready && !done) {   // (step end)
    VetRayBeta();
    vray_bft = -1.0;
  }
  if (s2) {
    std::swap(vgd_tds, vgd_tdp);
  }
  // I^n (vgd_tdp after a stage-2 sweep) is the next BDF2 history
  vgd_tdook = done;
  if (done) {
    std::swap(vgd_tdp, vgd_tdo);
    vgd_tdot = pm->time;
  }
  // SDIRK2 rays: vgd_tdp is dead here (HrTdStage1Vec makes it again), so the dump and
  // the builds hold one array
  const bool tv = sd && !done;   // (the lines' stage 2 below reads I^n)
  if (!tv) {vgd_tdp = RayArr5D();}
  if (done) {
    cln_havec = false;
  } else if (sd) {
    vgd_tdnm = true;   // the next stage closure rewrites cln_s (ClosureExtrap)
    lc_s2 = tv && vgd_tds2;
    RayBuild();
    lc_s2 = false;
    vgd_tdnm = false;
    if (tv) {vgd_tdp = RayArr5D();}
    cln_havec = false;
  } else {
    ClosureAfterSolve();
    CellsWithoutRays();
  }
  if (cln_raybad) RadVetFatal("the rays of an accepted step are not finite");
  LcThin();
  vgd_tdq = 0.0;
  vgd_tdst[0] = vgd_tdst[1] = -1.0;
  vgd_tds2ok = false;
  vgd_tdrcyc = -1;
  DbgSums("acc");   // (dbg_rst_sums)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::JudgeEndGas
//! \brief before a step is accepted (DtRetry::Failed): gas that ends it at |v|/c >= 1/2
//! fails it, as gas that starts a solve there fails the solve (RaySourceCheck).  The
//! rays' O(v/c) source would end the run on it (HrTdAccept, the next step's first solve),
//! where no smaller dt can follow any more

void RadiationVet::JudgeEndGas() {
  if (dtr_fail || !cln_feedback || !(vray_ready || cln_loc)) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int ni = id.nx1, nji = id.nx2*ni, nkji = id.nx3*nji, is = id.is, js = id.js;
  const int ks = id.ks;
  SolveArgs x = MakeArgs();
  auto uh = FluidRef::Get(pmy_pack).u0;
  Real b2 = 0.0;
  Kokkos::parallel_reduce("vet_end_gas", SolveRp256(DevExeSpace(), 0,
                                                    pmy_pack->nmb_thispack*nkji),
  KOKKOS_LAMBDA(const int q, Real &mx) {
    const int m = q/nkji, k = ks + (q%nkji)/nji, j = js + (q%nji)/ni, i = is + q%ni;
    Real p[3];
    FaceFrameGasMomentum(x, uh, m, k, j, i, p);   // (orthonormal, as VetRayBeta's)
    mx = fmax(mx, (SQR(p[0]) + SQR(p[1]) + SQR(p[2]))/SQR(uh(m,IDN,k,j,i)));
  }, Kokkos::Max<Real>(b2));
  b2 = GlobalReduce(b2, true)/SQR(c_light);
  if (b2 < 0.25) return;
  dtr_fail = true;
  dtr_why = 11;
  dtr_resid = sqrt(b2);
  if (global_variable::my_rank == 0) {
    std::printf("CLEAN WARNING cycle %d: the step ends with gas at |v|/c = %.3e >= 1/2: "
                "rejected\n", pmy_pack->pmesh->ncycle, dtr_resid);
  }
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::HrTdStage2Ok
//! \brief stage 2 sweeps the rays for its closure: this step's stage-1 vector is made
//! (SDIRK2 rays, the stage-1 stamp)

bool RadiationVet::HrTdStage2Ok() const {
  const Mesh *pm = pmy_pack->pmesh;
  return vgd_tds2 && vgd_tdp.is_allocated() && vgd_tdst[0] == pm->time &&
         vgd_tdst[1] == pm->dt;
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::HrTdLateReady
//! \brief the one build, stage 1: no sweep. Its closure is ClosureExtrap's line
//! through two t^{n+1} sets (cln_used1), and the BDF2 history I^{n-1} is valid and
//! earlier

bool RadiationVet::HrTdLateReady() const {
  return vgd_tds2 && cln_used1 && vgd_tdook && vgd_tdot < pmy_pack->pmesh->time &&
         vgd_tdo.is_allocated() && vgd_tds.is_allocated();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdLatePrep
//! \brief the one build, a restart's first stage 1 with a file that holds I^n and
//! I^{n-1}: the lines, their cut, and I^n, I^{n-1} from the file without a walk, so the
//! step takes the one build as the straight run does

void RadiationVet::HrTdLatePrep() {
  if (vgd_tds.is_allocated() || !HrTdFileFits()) return;
  if (!vgd_on && vgd_slab < 0) RaySlabSelect();
  if (!vray_ready) VetRayInit();
  // the file's ray cut (RayCut has not run yet)
  if (cln_rcut_on && cln_init && cln_rcut >= 0) {vray_icut = cln_rcut;}
  LcTdInit();
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::HrTdLate2
//! \brief the one build, stage 2: stage 1 did not sweep (no stage-1 stamp of this
//! step), so stage 2's sweep is the rays' BDF2 step; so is a repeated one (the stage-2
//! stamp), again from I^n, I^{n-1} (as a stage sweep it would run on from I^{n+1})

bool RadiationVet::HrTdLate2() const {
  const Mesh *pm = pmy_pack->pmesh;
  return HrTdLateReady() &&
         (!(vgd_tdst[0] == pm->time && vgd_tdst[1] == pm->dt) ||
          (vgd_td2st[0] == pm->time && vgd_td2st[1] == pm->dt));
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdBdfVec
//! \brief the one build: the BDF2 step as one sweep, I^{n+1} - dt/a0 R(I^{n+1}) = V,
//! w = dt/dt_{n-1}, a0 = (1 + 2w)/(1 + w), V = ((1 + w) I^n - w^2/(1 + w) I^{n-1})/a0
//! in vgd_tdp, q = a0/(c dt); stamps the step

void RadiationVet::HrTdBdfVec() {
  Mesh *pm = pmy_pack->pmesh;
  const Real w = pm->dt/(pm->time - vgd_tdot);
  const Real a0 = (1.0 + 2.0*w)/(1.0 + w);
  const Real b1 = (1.0 + w)/a0, b2 = w*w/((1.0 + w)*a0);
  LcTdVec(true, -b2, b1);
  vgd_tdq = a0/(c_light*pm->dt);
  vgd_tdst[0] = pm->time;
  vgd_tdst[1] = pm->dt;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdKeep
//! \brief after a walk: a fresh run's static light is I^0, a stage-1 walk leaves the
//! stage vector, an accepted step's (q > 0) is I^{n+1}

void RadiationVet::HrTdKeep() {
  if (vgd_tdf || cln_insteady) {   // I^0
    LcTdCopy();
    vgd_tdf = false;
    return;
  }
  if (vgd_tds1) {HrTdStage1Vec(); return;}
  if (vgd_tdq > 0.0) {LcTdCopy();}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdStage1Vec
//! \brief SDIRK2 rays: vgd_tdp = I^n + (1 - g)/g (Y1 - I^n); the stamp marks this step's
//! stage 1

void RadiationVet::HrTdStage1Vec() {
  Mesh *pm = pmy_pack->pmesh;
  vgd_tdst[0] = pm->time;
  vgd_tdst[1] = pm->dt;
  vgd_tds2ok = false;
  if (!vgd_tds2) return;
  const Real g = imex_sdirk2::Gamma();
  LcTdVec(false, (1.0 - g)/g, (2.0*g - 1.0)/g);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdRst
//! \brief the restart channels, cell-sized (-1 in the ghosts): I^n (HrTdNd channels of
//! vgd_tds), I^{n-1} (as many, of vgd_tdo), its time (-1e300: none), iw's E^n, and a 0
//! (the file's layout has a slot there). mb >= 0 (dump writer, HrTdRstTo): MeshBlock mb's
//! channels c0 .. c0 + nc - 1 alone

void RadiationVet::HrTdRst(const int mb, const int c0, const int nc) {
  if (!vgd_tds.is_allocated()) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = HrTdNd();
  const int is = id.is, js = id.js, ks = id.ks;
  const int nt = 2*n, ne = nt + 1, nz = nt + 2;   // the time's, E^n's and the 0's channel
  const int m0 = (mb < 0) ? 0 : mb, q0 = (mb < 0) ? 0 : c0, nq = (mb < 0) ? nz + 1 : nc;
  const int nr0 = (mb < 0) ? nmb : 1;
  if (vgd_tdr.extent_int(0) != nr0 || vgd_tdr.extent_int(1) != nq) {   // (dump: kept)
    RV_REALLOC(vgd_tdr, nr0, nq, u0.extent_int(2), u0.extent_int(3),
                    u0.extent_int(4));
  }
  Kokkos::deep_copy(DevExeSpace(), vgd_tdr, -1.0);
  auto vr = vgd_tdr;
  auto ts = vgd_tds, to = vgd_tdo;
  auto iw_ = iw;
  const bool lok = vgd_tdook && vgd_tdo.is_allocated();
  const Real lt = lok ? vgd_tdot : -1.0e300;
  par_for("vet_hr_tdrw", DevExeSpace(), 0, vr.extent_int(0) - 1, 0,
          u0.extent_int(2) - 1, 0, u0.extent_int(3) - 1, 0, u0.extent_int(4) - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (ne >= q0 && ne < q0 + nq) vr(m,ne-q0,k,j,i) = iw_(m+m0,VET_IW_EN,k,j,i);
    if (nz >= q0 && nz < q0 + nq) vr(m,nz-q0,k,j,i) = 0.0;
    if (nt >= q0 && nt < q0 + nq) vr(m,nt-q0,k,j,i) = lt;
  });
  if (lc_old == 0) {return;}
  par_for("vet_hr_tdr", DevExeSpace(), 0, vr.extent_int(0) - 1, 0,
          ts.extent_int(1) - 1, 0, id.nx2 - 1, 0, id.nx3 - 1, 0, nq - 1,
  KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int q) {
    const int c = q + q0;
    if (c < n) vr(m,q,k+ks,j+js,i+is) = ts(m+m0,i,j,k,c);
    if (lok && c >= n && c < 2*n) vr(m,q,k+ks,j+js,i+is) = to(m+m0,i,j,k,c-n);
  });
}

}  // namespace radvet
