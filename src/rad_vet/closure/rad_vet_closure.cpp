//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure.cpp
//! \brief the closure of the solve: each cell's Eddington tensor D, half-range factors
//! h+- and non-locality C1, from the rays' moments: what a stage starts with
//! (extrapolated from the last steps), and what the passes set anew.
//!
//!  called from: rad_vet_closure_td.cpp, rad_vet_closure_trace.cpp, rad_vet_tasks.cpp,
//!  rad_vet_closure_rays.cpp (PredictState) and others
//!  calls into: rad_vet_bvals.cpp, rad_vet_closure_trace.cpp, rad_vet_closure_td.cpp,
//!  rad_vet_closure_rays.cpp (HrShapes) and others

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <utility>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "eos/eos.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rad_vet_closure.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/ray_segment.hpp"
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/deep_copy_across.hpp"
#include "utils/imex_sdirk2.hpp"
#include "utils/repro_sum.hpp"

using deep_copy_across::DeepCopyAcross;

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::StageClosure
//! \brief the closure a stage solve starts with

void RadiationVet::StageClosure() {
  const radvet::PhaseMark ph_mark("ph:mom_closure");
  if (cln_loc) {   // (closure = m1 | fld)
    if (t2_solve == VET_T2S_STAGE1) StageScratch(false);
    LocalClosure(false);
    return;
  }
  if (t2_solve == VET_T2S_STAGE1) HrTdLatePrep();   // (the one build, restart)
  if (t2_solve == VET_T2S_STAGE1) DbgSums("s1");     // (dbg_rst_sums)
  // from the gas before the stage increments
  ClosureExtrap();
  if (t2_solve == VET_T2S_STAGE1) DbgSums("s1x");
  if (t2_solve == VET_T2S_STAGE1) StageScratch(false);
  HrShapes();   // the faces' shares of the extrapolated closure
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureExtrap
//! \brief the stage closure from ray moments of converged solutions, extrapolated
//! linearly in time (exact for S and inflow linear in t).
//! sdirk2: stage 1 the line through the last two steps' stage-1 sets, stage 2 the line
//! through the last and this step's (the one build: stage 1's line to t^{n+1}): a
//! time difference of two converged sets of one kind
//! (not a backward-Euler set, not across a ring reset), reaching at most cln_reach set
//! spacings ahead, else the latest set is held. A cell's moments on the line stay those
//! of a light (MomentLine::Light); cells without rays keep the latest moments (counted);
//! first step, restart and backward Euler use t^n alone (or build it)

void RadiationVet::ClosureExtrap() {
  const Real time = pmy_pack->pmesh->time;
  const Real dt = pmy_pack->pmesh->dt;
  cln_nguard = 0;
  if (t2_solve == VET_T2S_STAGE1) {cln_used1 = false;}
  if (t2_solve != VET_T2S_STAGE2) cln_tp = 1.0e300;
  // stage 2: the line through two stage-1 sets, the last not from backward Euler, a
  // restart or a ring jump
  const bool usec = t2_solve == VET_T2S_STAGE2 && cln_have_c && !cln_cand_be &&
                    cln_have_n && cln_tn < time && cln_tm > cln_tn;
  // the one build, stage 2: the line through the t^{n-1}, t^n sets to t^{n+1}, for
  // the solve before the sweep, whose E and F are the rays' source (stage 1's closure
  // would be (1 - g) dt too old: first order in thin moving gas)
  const bool use2 = t2_solve == VET_T2S_STAGE2 && !usec && HrTdLate2() &&
                    cln_to < cln_tn && LineReaches(time + dt, cln_tn, cln_to);
  if (t2_solve == VET_T2S_STAGE2 && !usec && !use2) return;

  // a new step: the last stage-1 set (before t^n+1) becomes t^n's, t^n's moves to
  // cln_mo for stage 1's line, and this step's set is written into the third buffer, so
  // a dt_retry (which puts back the handles, not the contents) finds both sets intact
  const Real tprev = cln_tn;
  const bool pok = cln_have_n && !cln_cand_be;
  bool shifted = false;
  if (cln_have_c && cln_tm <= time) {
    shifted = true;
    HistArr5D spare = cln_mo;
    cln_mo = cln_mn;
    cln_mn = cln_mc;
    cln_mc = spare;
    std::swap(cln_ln, cln_lc);
    cln_tn = cln_tm;
    cln_have_n = true;
    cln_have_c = false;
  }
  if (cln_hsmo && t2_solve == VET_T2S_STAGE1) {   // (StageScratch)
    if (!shifted) RadVetFatal("U* lies in a moment set that this stage reads");
    cln_hsmo = false;
  }
  if (!cln_have_n || !(cln_tn <= time)) {
    BuildClosure();
    // a fresh start's backward-Euler step: keep the moments it takes (ClosureRedo); a
    // redo's I^0 is made again by the build above, then the redo's closure is set
    if (pmy_pack->pmesh->ncycle == 0 && !cln_insteady && t2_solve < VET_T2S_STAGE1 &&
        cln_redo_n >= 0) {
      if (cln_redo_n > 0) {
        ClosureRedoSet();
        ClosureExtrap();
        return;
      }
      if (!dtr_on && global_variable::my_rank == 0) {
        std::printf("<rad_vet> NOTE hrflux: no first-step closure redo without "
                    "<time>/dt_retry\n");
      }
      if (!dtr_on) cln_redo_n = -1;
      // (over cln_mo, which holds no set before the second step; ClosureRedoSet)
      if (dtr_on && cln_redo_c.size() != cln_mc.size()) {
        cln_redo_c = (cln_mo.size() == cln_mc.size()) ? cln_mo
                     : HistArr5D("vet_hr_c0b", cln_mc.layout());
      }
      if (dtr_on) RayMoments(cln_redo_c, false);
    }
    return;
  }

  // the line M(t) = Mb + (t - tb)/(tb - ta) (Mb - Ma) at the stage time ts
  const bool stage = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  Real ts = time + dt;
  if (t2_solve == VET_T2S_STAGE1) {
    const imex_sdirk2::Tableau tb = imex_sdirk2::Make();
    ts = time + (tb.a21 + tb.g)*dt;
  }
  // stage 1: the line through the last two stage-1 sets (no hold of a step-old set)
  const bool use1 = t2_solve == VET_T2S_STAGE1 && shifted && pok && tprev < cln_tn &&
                    LineReaches(ts, cln_tn, tprev);
  const bool line = (stage && usec) || use1 || use2;
  if (use1) cln_used1 = true;
  if (t2_solve == VET_T2S_STAGE1) {
    cln_tp = (shifted && pok && tprev < cln_tn) ? tprev : 1.0e300;
  }
  if (t2_solve == VET_T2S_STAGE1) cln_to = use1 ? tprev : 1.0e300;
  auto ma = (use1 || use2) ? cln_mo : cln_mn;
  auto mb = usec ? cln_mc : cln_mn;
  const Real wx = (use1 || use2) ? (ts - cln_tn)/(cln_tn - cln_to) :
                  (line ? (ts - cln_tm)/(cln_tm - cln_tn) : 0.0);
  auto mn = usec ? cln_mc : cln_mn;   // a guarded cell: the latest moments

  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const int ni = ie - is + 1, nj = je - js + 1, nk = ke - ks + 1;
  auto cs = cln_s;
  const int ns = cs.extent_int(1);
  // (the line's step past the last set: at the share that the trend holds,
  // cln_lc, cln_ln)
  auto lg = cln_lg;
  if (line && (use1 || usec)) {
    auto ln = usec ? cln_lc : cln_ln;
    par_for("cln_line_share", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      lg(m,0,k,j,i) = ln(m,k-ks,j-js,i-is);
      lg(m,1,k,j,i) = ma(m,CLN_J,k-ks,j-js,i-is);
      lg(m,2,k,j,i) = mb(m,CLN_J,k-ks,j-js,i-is);
    });
    GhostFill(cln_lg, 0, 3);
  }
  auto valid = cln_v;
  SolveArgs x = MakeArgs();
  // the line itself, each cell brought back to moments that a light can have (Light)
  int nguard = 0, nbad = 0;
  Real emax = 0.0;
  const bool edge = EdgeFaces();
  DvceArray3D<int> erep;   // (the cells under a coarser layer that take the last set: EdgeLine)
  if (edge) erep = DvceArray3D<int>("cln_edge_rep", nmb1 + 1, nk, nj);
  Kokkos::parallel_reduce("cln_extrap",
                          SolveRpLb2(DevExeSpace(), 0, (nmb1 + 1)*nk*nj*ni),
  KOKKOS_LAMBDA(const int t, int &ng, int &nb, Real &em) {
    const int i = is + t%ni;
    const int j = js + (t/ni)%nj;
    const int k = ks + (t/(ni*nj))%nk;
    const int m = t/(ni*nj*nk);
    const int kr = k - ks, jr = j - js, ir = i - is;
    const int kb = KpSlot(x.cub);
    MomentLine q{ma, mb, mn, m, kr, jr, ir, ns, kb, wx};
    if (line) {
      q.sh = LineShare(lg, x.cub, m, k, j, i);
      q.Sizes();
    }
    // (rays in both sets)
    const bool ok = line && ma(m,CLN_J,kr,jr,ir) > 0.0 && q[CLN_J] > 0.0;
    if (ok) {
      nb += q.Light(x, k, j, i) ? 1 : 0;
      em = fmax(em, q.ep);
    } else {
      Real z = 0.0;   // (moments not finite are not replaced: StoreMoments)
      for (int n = 0; n < ns; ++n) z += CellMoment(n, kb) ? q[n] : 0.0;
      if (Kokkos::isfinite(z)) {
        if (line && mn(m,CLN_J,kr,jr,ir) > 0.0) ++ng;
        // cubed sphere: face sums, held on both sides, stay extrapolated alike
        q.rep = true;
        q.all = !x.cub;
      }
    }
    if (edge && i == ie) erep(m,kr,jr) = q.rep && q.all;
    StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_NQ);
  }, Kokkos::Sum<int>(nguard), Kokkos::Sum<int>(nbad), Kokkos::Max<Real>(emax));
  if (edge) EdgeLine(ma, mb, mn, line, wx, erep);
  if (line && cln_verbose > 0) {
    const Real nb = GlobalReduce(static_cast<Real>(nbad), false);
    const Real em = GlobalReduce(emax, true);
    if ((nb > 0.0 || em > 0.0) && global_variable::my_rank == 0) {
      std::printf("<rad_vet> closure line cycle %d t2s %d: a half range's stress held to "
                  "its light in %.0f cells; isotropic light added, at most %.2e of J\n",
                  pmy_pack->pmesh->ncycle, t2_solve, nb, em);
    }
  }
  cln_nguard = static_cast<int>(GlobalReduce(nguard, false));

  // a restart before its first ray build: iw's E^n is the file's (HrTdRst)
  if (vgd_tdrh.extent_int(1) > 2 && !vgd_tds.is_allocated()) {
    const int c = vgd_tdrh.extent_int(1) - 2;   // (vgd_tdrh: on the host)
    for (int m = 0; m < vgd_tdrh.extent_int(0); ++m) {
      DeepCopyAcross(Kokkos::subview(iw, m, VET_IW_EN, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL),
                     Kokkos::subview(vgd_tdrh, m, c, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL));
    }
  }
  ClosureFill();
  ClosureGhosts();
  cln_ysl = -1;   // (a new D)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BuildClosure
//! \brief builds the closure once per step and dt: a steady sweep of the state at t^n.  A
//! start's: the light it leaves is I^0, the time-dependent lines' first past.  The hydro
//! has moved u0 on by now, u1 is still U^n's: of the moved gas I^0 was wrong by O(dt), and
//! with it the light at all later times

void RadiationVet::BuildClosure() {
  const radvet::PhaseMark ph_mark("ph:mom_closure");
  const Real time = pmy_pack->pmesh->time;
  const Real dt = pmy_pack->pmesh->dt;
  if (cln_havec && time == cln_tc && dt == cln_dtb) return;

  const bool gas = FluidRef::Get(pmy_pack).on && !cln_insteady;
  if (gas) {StartGas(true);}
  PredictState();
  TraceRays();
  if (cln_opsaved) Kokkos::deep_copy(opac, cln_opb);
  if (gas) {StartGas(false);}
  ClosureFill(true);
  ClosureGhosts();
  cln_ysl = -1;   // (a new D)

  cln_tc = time;
  cln_dtb = dt;
  cln_havec = true;
  cln_cip = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::StartGas
//! \brief the gas at t^n (on: u1, b1) in the place of the stage's (u0, b0), with its
//! opacities and beta; off: the stage's again

void RadiationVet::StartGas(const bool on) {
  if (fl_mhd) {
    std::swap(pmy_pack->pmhd->u0, pmy_pack->pmhd->u1);
  } else {
    std::swap(pmy_pack->phydro->u0, pmy_pack->phydro->u1);
  }
  const bool hold = emag_hold;
  EmagBuild(on ? 0.0 : (hold ? imex_sdirk2::Gamma() : 1.0));
  emag_hold = true;   // (Opacity: this field's)
  (void) Opacity(nullptr, 0);
  emag_hold = hold;
  if (cln_feedback && vray_ready) {VetRayBeta();}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PredictState
//! \brief the current state for the formal solution in iw (E, T, F; opac if
//! T-dependent)

void RadiationVet::PredictState() {
  cln_iwiter = false;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int n1 = indcs.nx1 + 2*indcs.ng;
  int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng) : 1;
  int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng) : 1;
  int nmb1 = pmy_pack->nmb_thispack - 1;

  FluidRef fl = FluidRef::Get(pmy_pack);
  const bool fluid = fl.on;

  // opacities at this state; the solve itself uses those of the stage
  cln_opsaved = fluid && !opac_zero && (opacity_type != VET_OPAC_CONST);
  if (cln_opsaved) {
    if (cln_opb.extent_int(1) != opac.extent_int(1)) {
      RV_REALLOC(cln_opb, opac.extent_int(0), opac.extent_int(1),
                      opac.extent_int(2), opac.extent_int(3), opac.extent_int(4));
    }
    Kokkos::deep_copy(cln_opb, opac);
  }
  const bool new_opac = cln_opsaved;

  auto iw_ = iw;
  auto u0_ = u0;
  auto uh = fl.u0;
  auto eos = fl.eos;
  auto opac_ = opac;
  int otype = opacity_type;
  Real kp = kappa_p, ke_ = kappa_e, kf = kappa_f, ksc = kappa_s;
  Real rref = opac_rho_ref, tref = opac_t_ref, aa = opac_a, bb = opac_b;
  VetOpacTab otab_ = otab;
  SolveArgs x = MakeArgs();

  SolveFor("cln_predict", nmb1, 0, n3-1, 0, n2-1, 0, n1-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const bool active = (k >= ks && k <= ke && j >= js && j <= je && i >= is && i <= ie);
    Real e = u0_(m,VET_E,k,j,i), d = 1.0, t = 0.0;
    if (fluid) {
      d = uh(m,IDN,k,j,i);
      Real mom[3] = {uh(m,IM1,k,j,i), uh(m,IM2,k,j,i), uh(m,IM3,k,j,i)};
      // cubed sphere: covariant m_a, the metric KE through the frame of y
      Real pv[3];
      GasVector(x, m, k, j, i, mom, pv);
      const Real ekin = 0.5*(SQR(pv[0]) + SQR(pv[1]) + SQR(pv[2]))/fmax(d, eos.dfloor);
      // (the gas at its tfloor where its eint is below that, counted: CLEAN CLAMP eint)
      const Real ef = eos.EnergyFromTemperature(d, eos.tfloor);
      Real eint_h = GasEint(x, uh, ekin, m, k, j, i);
      if (!(eint_h >= ef)) {   // (counted once per cell: the active ones)
        if (active) ClampCount(x.ccnt, VET_CC_EI);
        eint_h = ef;
      }
      t = eos.Temperature(d, eint_h);
    }

    if (active) {
      iw_(m,VET_IW_EN,k,j,i) = e;
      iw_(m,VET_IW_TP,k,j,i) = t;
      iw_(m,VET_IW_F1,k,j,i) = u0_(m,VET_F1,k,j,i);
      iw_(m,VET_IW_F2,k,j,i) = u0_(m,VET_F1+1,k,j,i);
      iw_(m,VET_IW_F3,k,j,i) = u0_(m,VET_F1+2,k,j,i);
    }
    if (new_opac) {
      Real op, oe, of, os;
      if (otype == VET_OPAC_TABLE) {
        VetTableOpacities(otab_, d, t, op, oe, of, os);
        VetScatterEos(otab_, eos, d, t, of, os);
      } else {
        VetOpacities(otype, d, t, kp, ke_, kf, ksc, rref, tref, aa, bb, op, oe, of, os);
      }
      opac_(m,VET_OP_P,k,j,i) = d*op;
      opac_(m,VET_OP_E,k,j,i) = d*oe;
      opac_(m,VET_OP_T,k,j,i) = d*(of + os);
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureIterate
//! \brief closure from the formal solution of the current Newton iterate's E, T and F
//! (extrap1: pass 1 of the stage-1 solve)

void RadiationVet::ClosureIterate() {
  const radvet::PhaseMark ph_mark("ph:mom_closure");
  lc_lvl = -1;
  IterateState(cln_feedback);
  // the rays' stage 1 from I^n, q = 1/(c g dt); SDIRK2 rays keep its stage vector
  // (HrTdKeep). Stage 2: the rays' stage 2 from that vector (in vgd_tds for the sweep,
  // HrTdKeep writes I^{n+1} there), kept in vgd_tdp for HrTdAccept
  // (only with this step's stage-1 vector: else the stage-1 path, I^n untouched)
  // the one build: stage 2's BDF2 sweep from I^n, I^{n-1} (HrTdBdfVec sets q)
  const bool l2 = (t2_solve == VET_T2S_STAGE2) && HrTdLate2();
  const bool s2 = ((t2_solve == VET_T2S_STAGE2) && HrTdStage2Ok()) || l2;
  vgd_tdq = 1.0/(c_light*pmy_pack->pmesh->dt*imex_sdirk2::Gamma());
  if (l2) HrTdBdfVec();
  if (cln_feedback && vray_ready) {VetRayBeta(true); vray_bft = -1.0;}   // (iterate)
  vgd_tds1 = !s2;
  if (s2) {std::swap(vgd_tds, vgd_tdp);}
  lc_s2 = s2;
  TraceRays();
  lc_s2 = false;
  if (s2) {
    std::swap(vgd_tds, vgd_tdp);
    vgd_td2st[0] = pmy_pack->pmesh->time;
    vgd_td2st[1] = pmy_pack->pmesh->dt;
  }
  vgd_tds1 = false;
  vgd_tdq = 0.0;
  // the t^{n+1} set (stage 2's sweep) is the next line's
  if (s2) {
    RayMoments(cln_mc, false);
    cln_tm = pmy_pack->pmesh->time + pmy_pack->pmesh->dt;
    ClosureTrend();
    cln_have_c = true;
    cln_cand_be = false;   // (no ring jump since ROTFIX2)
    LcDelay();
  }
  ClosureFill(true);
  HrShapes();   // (the filled cells' too, as StageClosure)
  ClosureGhosts();
  cln_ysl = -1;   // (a new D)
  cln_havec = false;
  cln_cip = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureTrend
//! \brief with the set at t^{n+1} (cln_mc), each cell's share phi of
//! the line's step past it.  The closure answers the light with a gain of the other sign:
//! the line at full weight turns that into a swing of period 2 already at a gain of 1/3,
//! the held closure at 1.  With d1 the last step's change of the vector (K/J, H+-/J), d0
//! the one before, both per time:  r = (d0.d1)/(d1.d1) in [0, 1], phi = r (2 - r):  0
//! where the change turns back; 1 - (1 - r)^2, so that a smooth trend, 1 - r = O(dt),
//! loses O(dt^2) of the step (phi = r itself lost O(dt): as large as the line's own
//! error).  One share a cell, of the whole vector: single components sit at round-off or
//! turn somewhere all the time, and a cell's moments stay those of one line.  Until three
//! sets of rays are there (a start; a restart file without shares) the whole
//! line: a swing needs three sets to show, a held step costs a whole one

void RadiationVet::ClosureTrend() {
  if (!(cln_have_n && cln_tp < cln_tn && cln_tn < cln_tm)) {
    Kokkos::deep_copy(DevExeSpace(), cln_lc, 1.0f);
    return;
  }
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto ma = cln_mo, mb = cln_mn, mc = cln_mc;
  auto lc = cln_lc;
  const Real s = (cln_tm - cln_tn)/(cln_tn - cln_tp);
  constexpr float tiny = std::numeric_limits<float>::min();
  const int n1 = id.nx1, n2 = id.nx2, n3 = id.nx3;
  Real sum = 0.0, nh = 0.0;
  Kokkos::parallel_reduce("cln_trend", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          pmy_pack->nmb_thispack*n3*n2*n1),
  KOKKOS_LAMBDA(const int t, Real &sm, Real &nz) {
    const int i = t%n1, j = (t/n1)%n2, k = (t/(n1*n2))%n3, m = t/(n1*n2*n3);
    const Real ja = ma(m,CLN_J,k,j,i), jb = mb(m,CLN_J,k,j,i), jc = mc(m,CLN_J,k,j,i);
    Real d01 = 0.0, d11 = 0.0;
    if (ja > 0.0 && jb > 0.0 && jc > 0.0) {
      for (int n = CLN_D11; n < CLN_C1; ++n) {
        const Real b = mb(m,n,k,j,i)/jb;
        const Real d1 = mc(m,n,k,j,i)/jc - b, d0 = s*(b - ma(m,n,k,j,i)/ja);
        const Real g = (n >= CLN_D11 + 3 && n < CLN_HP) ? 2.0 : 1.0;   // (D12 = D21 ..)
        d01 += g*d0*d1;
        d11 += g*d1*d1;
      }
    }
    const Real r = (d11 > 0.0 && d01 > 0.0) ? fmin(d01/d11, 1.0) : 0.0;
    // (a share below the floats' normal range is none: the restart file's 5 bytes do not
    // hold it, and RestartOutput stops at a value that it would change)
    const float sh = static_cast<float>(r*(2.0 - r));
    lc(m,k,j,i) = (sh < tiny) ? 0.0f : sh;
    sm += lc(m,k,j,i);
    nz += (d11 > 0.0 && !(d01 > 0.0)) ? 1.0 : 0.0;
  }, sum, nh);
  if (cln_verbose > 0) {
    const Real sa = GlobalReduce(sum, false), na = GlobalReduce(nh, false);
    if (global_variable::my_rank == 0) {
      std::printf("<rad_vet> closure line cycle %d: mean share %.4f, %.0f cells turned "
                  "back (held)\n", pmy_pack->pmesh->ncycle,
                  sa/(static_cast<Real>(pmy_pack->pmesh->nmb_total)*n1*n2*n3), na);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::IterateState
//! \brief the rays' state in iw: the Newton iterate's E and T, u0's F or (fit, inside the
//! gas-coupled passes) the iterate's, the cell F rows' of E_k: u0 still holds F^n there,
//! which would lag the rays' E0 and the cut's I by O(dt) (as the beta of VetRayBeta)

void RadiationVet::IterateState(const bool fit) {
  cln_iwiter = true;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  auto iw_ = iw;
  auto u0_ = u0;
  auto w = cln_w;
  SolveArgs x = MakeArgs();
  par_for("cln_clositer", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    iw_(m,VET_IW_EN,k,j,i) = RayPos(w(m,CLW_EK,k,j,i));
    iw_(m,VET_IW_TP,k,j,i) = w(m,CLW_T,k,j,i);
    Real f[3];
    for (int c = 0; c < 3; ++c) f[c] = fit ? x.fcell(m,c,k,j,i) : u0_(m,VET_F1+c,k,j,i);
    if (fit) ToHydroFrame(x, m, k, j, i, f);   // (cs: cln_fcell Cartesian)
    for (int c = 0; c < 3; ++c) iw_(m,VET_IW_F1+c,k,j,i) = f[c];
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureFill
//! \brief cells without ray radiation take the mean closure (D, h+-, k+) of their valid
//! neighbours, one layer per pass. face_thin: the first layer weights by E, so that a
//! barely lit neighbour does not count as much as a beam.  Moments not finite (the mark
//! NaN) are not filled: the solve fails (RaysBad).  A partly lit cell (mark 0 < s < 1,
//! closure_ray_min's smooth share, StoreMoments) takes s (its rays' closure) + (1 - s)
//! (the fill's mean); every neighbour counts with its mark s as a weight, so the closure
//! is C1 in each cell's J

void RadiationVet::ClosureFill(const bool built) {
  cln_sout = true;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const int dj = pmy_pack->pmesh->multi_d ? 1 : 0;
  const int dk = pmy_pack->pmesh->three_d ? 1 : 0;
  auto cs = cln_s;
  auto valid = cln_v;
  // D, h+- and, where held, k+ (cs: and k-, CLN_KMC = CLN_KP + 9; else k-^1 before
  // it): the slots t < CLN_C1, then kb + t - CLN_C1
  const int kb = KmSlot(KpSlot(pmy_pack->pmesh->use_cubed_sphere));
  const int nfl = CLN_C1 + std::max(std::min(NumClosureSlots(
                                  pmy_pack->pmesh->use_cubed_sphere, true) - kb, 18), 0);
  auto iw_ = iw;
  const Real efl = fmax(e_floor, 1.0e-300);
  // no cell without rays: the passes would change nothing
  if (!(CellsWithoutRays() > 0.0)) return;
  // the first pass's weight: E
  par_for("cln_fill_w", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    valid(m,2,k,j,i) = fmax(iw_(m,VET_IW_EN,k,j,i), efl);
  });
  GhostFill(cln_v, 2, 1);

  // after a build in cln_w.o's own allocation (dead there; its values are only read in
  // the same pass that wrote them) or in the arena's build scratch; else a per-call View
  const size_t nfsc = static_cast<size_t>(cln_s.extent(0))*nfl*cln_s.extent(2)*
                      cln_s.extent(3)*cln_s.extent(4);
  const bool fwo = built && cln_w.o.data() != nullptr && !MemArenaIn(cln_w.o.data()) &&
                   cln_w.o.span() >= nfsc;
  Real *const fpa = fwo ? cln_w.o.data() :
      built ? MemArenaBuild(nfsc) : nullptr;
  const DvceArray5D<Real> fsc = (fpa != nullptr) ?
      DvceArray5D<Real>(fpa, cln_s.extent_int(0), nfl, cln_s.extent_int(2),
                        cln_s.extent_int(3), cln_s.extent_int(4)) :
      DvceArray5D<Real>(Kokkos::view_alloc("cln_fsc", Kokkos::WithoutInitializing),
                        cln_s.extent_int(0), nfl, cln_s.extent_int(2),
                        cln_s.extent_int(3), cln_s.extent_int(4));
  constexpr int npass = 8;   // fill layers
  for (int pass = 0; pass < npass; ++pass) {
    // only what cln_fill reads: D, h+- (and the held k+), valid(0), at depth 1; callers
    // exchange all of cln_s afterwards; the last pass also valid(1)
    GhostDefer(cln_s, 0, CLN_C1, 1);
    if (nfl > CLN_C1) GhostDefer(cln_s, kb, nfl - CLN_C1, 1);
    GhostFill(cln_v, 0, (pass + 1 < npass) ? 1 : 2, true, 0, 1);
    // valid(1) marks the cells filled in this pass; only cells valid before it are read
    par_for("cln_fill", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real v0 = valid(m,0,k,j,i);
      valid(m,1,k,j,i) = v0;
      if (!(v0 < 1.0)) return;   // (lit, or NaN)
      Real sum[CLN_C1 + 18] = {0.0}, nv = 0.0;
      for (int kk = k-dk; kk <= k+dk; ++kk) {
        for (int jj = j-dj; jj <= j+dj; ++jj) {
          for (int ii = i-1; ii <= i+1; ++ii) {
            const Real vn = valid(m,0,kk,jj,ii);
            if (!(vn > 0.0) || (kk == k && jj == j && ii == i)) continue;
            const Real wt = ((pass == 0) ? valid(m,2,kk,jj,ii) : 1.0)*fmin(vn, 1.0);
            nv += wt;
            for (int t = 0; t < nfl; ++t) {
              sum[t] += wt*cs(m,(t < CLN_C1) ? t : kb + t - CLN_C1,kk,jj,ii);
            }
          }
        }
      }
      if (nv == 0.0) return;
      valid(m,1,k,j,i) = 1.0;
      // (a partly lit cell is read by its neighbours in this kernel: into fsc first)
      for (int t = 0; t < nfl; ++t) {
        const int n = (t < CLN_C1) ? t : kb + t - CLN_C1;
        const Real f = sum[t]/nv;
        if (v0 > 0.0) {
          fsc(m,t,k,j,i) = v0*cs(m,n,k,j,i) + (1.0 - v0)*f;
        } else {
          cs(m,n,k,j,i) = f;
        }
      }
    });
    par_for("cln_fill_mark", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real v0 = valid(m,0,k,j,i);
      if (v0 > 0.0 && v0 < 1.0 && valid(m,1,k,j,i) == 1.0) {
        for (int t = 0; t < nfl; ++t) {
          cs(m,(t < CLN_C1) ? t : kb + t - CLN_C1,k,j,i) = fsc(m,t,k,j,i);
        }
      }
      valid(m,0,k,j,i) = valid(m,1,k,j,i);
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::CellsWithoutRays
//! \brief the number of cells marked for the fill, over all ranks; NaN if a cell's
//! moments are not finite (StoreMoments): RaysBad

Real RadiationVet::CellsWithoutRays() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, ni = id.nx1, nji = id.nx2*ni;
  const int nkji = id.nx3*nji;
  auto valid = cln_v;
  const Kokkos::RangePolicy<> pol(DevExeSpace(), 0, pmy_pack->nmb_thispack*nkji);
  Real n = 0.0;
  Kokkos::parallel_reduce("cln_fill_n", pol, KOKKOS_LAMBDA(const int q, Real &a) {
    a += 1.0 - valid(q/nkji,0,ks+(q%nkji)/nji,js+(q%nji)/ni,is+q%ni);
  }, Kokkos::Sum<Real>(n));
  n = GlobalReduce(n, false);
  if (!std::isnan(n)) return n;
  int c = 0;
  Kokkos::parallel_reduce("cln_fill_bad", pol, KOKKOS_LAMBDA(const int q, int &a) {
    const Real v = valid(q/nkji,0,ks+(q%nkji)/nji,js+(q%nji)/ni,is+q%ni);
    if (v != v && q >= a) a = q + 1;
  }, Kokkos::Max<int>(c));
  RaysBad(c, "ray moments");
  return n;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureAfterSolve
//! \brief closure_form = extrap1: store the stage-1 closure's moments at
//! t^n + (a21 + g) dt, and a backward-Euler solve's at t^{n+1}

void RadiationVet::ClosureAfterSolve() {
  const radvet::PhaseMark ph_mark("ph:mom_closure");
  const Real time = pmy_pack->pmesh->time;
  const Real dt = pmy_pack->pmesh->dt;
  // (an sdirk2 stage's sets are stage 2's, ClosureIterate)
  if (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2) return;
  RayMoments(cln_mc);
  cln_tm = time + dt;
  cln_have_c = true;
  cln_cand_be = (t2_solve != VET_T2S_STAGE2);
  Kokkos::deep_copy(DevExeSpace(), cln_lc, 1.0f);   // (no trend yet)
}

}  // namespace radvet
