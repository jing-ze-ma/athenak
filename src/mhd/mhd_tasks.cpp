//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file mhd_tasks.cpp
//! \brief functions that control MHD tasks stored in tasklists in MeshBlockPack

#include <map>
#include <memory>
#include <string>
#include <utility>
#include <iostream>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "tasklist/task_list.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "bvals/top_ghost_prim_copy.hpp"
#include "coordinates/coordinates.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro_am.hpp"
#include "diffusion/viscosity.hpp"
#include "diffusion/resistivity.hpp"
#include "diffusion/conduction.hpp"
#include "srcterms/srcterms.hpp"
#include "bvals/bvals.hpp"
#include "shearing_box/shearing_box.hpp"
#include "shearing_box/orbital_advection.hpp"
#include "mhd/mhd.hpp"
#include "utils/c2p_track.hpp"
#include "utils/p_ledger.hpp"
#include "dyn_grmhd/dyn_grmhd.hpp"

namespace mhd {
//----------------------------------------------------------------------------------------
//! \fn void MHD::AssembleMHDTasks
//! \brief Adds mhd tasks to appropriate task lists used by time integrators.
//! Called by MeshBlockPack::AddPhysics function directly after MHD constructor
//! See comments Hydro::AssembleHydroTasks function for more details.

void MHD::AssembleMHDTasks(std::map<std::string, std::shared_ptr<TaskList>> tl) {
  TaskID none(0);

  // assemble "before_timeintegrator" task list
  // ---- the operator-split source (ProblemGenerator::user_split_func), the MHD twin of
  // the Hydro::RTStrangSplit pair in AssembleHydroTasks: half the cycle dt before the
  // integrator and half after, or (user_split_once) the full dt once after the last
  // stage. Each call is followed by the u0 halo/BC/ConToPrim tail (RTOpSplitBvals). A
  // null hook returns immediately, so every run that does not enrol one is unchanged.
  id.splitpre = tl["before_timeintegrator"]->AddTask(&MHD::RTStrangSplit, this, none);
  if (tracers.NTracer() > 0) {
    // the per-cycle tracer pass (floor drain, x_e recombination over the
    // full dt, x1 ghosts; mhd_tracers.cpp), after the RT half step, before the state is
    // saved for a dt retry
    id.trcsrc = tl["before_timeintegrator"]->AddTask(&MHD::TracerSource, this,
                                                     id.splitpre);
    id.savest = tl["before_timeintegrator"]->AddTask(&MHD::SaveMHDState, this,
                                                     id.trcsrc);
  } else {
    id.savest = tl["before_timeintegrator"]->AddTask(&MHD::SaveMHDState, this,
                                                     id.splitpre);
  }
  id.splitpst = tl["after_timeintegrator"]->AddTask(&MHD::RTStrangSplit, this, none);
  pmy_pack->split_hook_tasks = true;

  // assemble "before_stagen" task list
  id.irecv = tl["before_stagen"]->AddTask(&MHD::InitRecv, this, none);

  // assemble "stagen" task list
  id.copyu     = tl["stagen"]->AddTask(&MHD::CopyCons, this, none);
  id.flux      = tl["stagen"]->AddTask(&MHD::Fluxes, this, id.copyu);
  id.sendf     = tl["stagen"]->AddTask(&MHD::SendFlux, this, id.flux);
  id.recvf     = tl["stagen"]->AddTask(&MHD::RecvFlux, this, id.sendf);
  id.rkupdt    = tl["stagen"]->AddTask(&MHD::RKUpdate, this, id.recvf);
  id.srctrms   = tl["stagen"]->AddTask(&MHD::MHDSrcTerms, this, id.rkupdt);
  // the implicit radial radiative diffusion (<mhd>/rad_implicit_x1), in the same slot as
  // the hydro one: after the explicit update and BEFORE the u0 ghost exchange, so what
  // it writes is what is communicated. It must NOT be moved after MHD::CT, tempting as
  // the final face field is -- MHD::EField depends on RecvU_Shr, so u0 has already been
  // sent by then and the neighbours' ghost energies would miss this operator entirely.
  // Here bcc0 is the exact cell-centred form of the b0 that has not yet moved, which is
  // all the magnetic-energy subtraction needs (see MagEnergyCC).
  id.impcnd    = tl["stagen"]->AddTask(&MHD::ImplicitConduction, this, id.srctrms);
  // ... and the implicit TRANSVERSE radiative diffusion (<mhd>/rad_implicit_ang) right
  // after it: the two are operator-split from each other and from the MHD update
  id.imptrc    = tl["stagen"]->AddTask(&MHD::ImplicitTransverseConduction, this,
                                       id.impcnd);
  id.sendu_oa  = tl["stagen"]->AddTask(&MHD::SendU_OA, this, id.imptrc);
  id.recvu_oa  = tl["stagen"]->AddTask(&MHD::RecvU_OA, this, id.sendu_oa);
  id.restu     = tl["stagen"]->AddTask(&MHD::RestrictU, this, id.recvu_oa);
  id.sendu     = tl["stagen"]->AddTask(&MHD::SendU, this, id.restu);
  id.recvu     = tl["stagen"]->AddTask(&MHD::RecvU, this, id.sendu);
  id.sendu_shr = tl["stagen"]->AddTask(&MHD::SendU_Shr, this, id.recvu);
  id.recvu_shr = tl["stagen"]->AddTask(&MHD::RecvU_Shr, this, id.sendu_shr);
  id.efld      = tl["stagen"]->AddTask(&MHD::EField, this, id.recvu_shr);
  id.sende     = tl["stagen"]->AddTask(&MHD::SendE, this, id.efld);
  id.recve     = tl["stagen"]->AddTask(&MHD::RecvE, this, id.sende);
  id.ct        = tl["stagen"]->AddTask(&MHD::CT, this, id.recve);
  id.sendb_oa  = tl["stagen"]->AddTask(&MHD::SendB_OA, this, id.ct);
  id.recvb_oa  = tl["stagen"]->AddTask(&MHD::RecvB_OA, this, id.sendb_oa);
  id.restb     = tl["stagen"]->AddTask(&MHD::RestrictB, this, id.recvb_oa);
  id.sendb     = tl["stagen"]->AddTask(&MHD::SendB, this, id.restb);
  id.recvb     = tl["stagen"]->AddTask(&MHD::RecvB, this, id.sendb);
  id.sendb_shr = tl["stagen"]->AddTask(&MHD::SendB_Shr, this, id.recvb);
  id.recvb_shr = tl["stagen"]->AddTask(&MHD::RecvB_Shr, this, id.sendb_shr);
  id.bcs       = tl["stagen"]->AddTask(&MHD::ApplyPhysicalBCs, this, id.recvb_shr);
  id.prol      = tl["stagen"]->AddTask(&MHD::Prolongate, this, id.bcs);
  id.c2p       = tl["stagen"]->AddTask(&MHD::ConToPrim, this, id.prol);
  id.newdt     = tl["stagen"]->AddTask(&MHD::NewTimeStep, this, id.c2p);

  // assemble "after_stagen" task list
  id.csend = tl["after_stagen"]->AddTask(&MHD::ClearSend, this, none);
  // although RecvFlux/U/E/B functions check that all recvs complete, add ClearRecv to
  // task list anyways to catch potential bugs in MPI communication logic
  id.crecv = tl["after_stagen"]->AddTask(&MHD::ClearRecv, this, id.csend);

  return;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::SaveMHDState
//! \brief Copy primitives and bcc before step to enable computation of time derivatives,
//! for example to compute jcon in GRMHD.

TaskStatus MHD::SaveMHDState(Driver *pdrive, int stage) {
  if (wbcc_saved) {
    Kokkos::deep_copy(DevExeSpace(), wsaved, w0);
    Kokkos::deep_copy(DevExeSpace(), bccsaved, bcc0);
  }
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::InitRecv
//! \brief Wrapper task list function to post non-blocking receives (with MPI), and
//! initialize all boundary receive status flags to waiting (with or without MPI). Note
//! this must be done for communication of BOTH conserved (cell-centered) and
//! face-centered fields AND their fluxes (with SMR/AMR).

TaskStatus MHD::InitRecv(Driver *pdrive, int stage) {
  // post receives for U
  TaskStatus tstat = TaskStatus::complete;
  // skipped on BOTH sides (no Irecv here, no send in SendU): ClearRecv/ClearSend then
  // wait on the previous stage's already completed requests, which return at once
  if (!rkg_skip_u) {
    tstat = pbval_u->InitRecv(nmhd+nscalars);
    if (tstat != TaskStatus::complete) return tstat;
  }
  // post receives for B
  tstat = pbval_b->InitRecv(3);
  if (tstat != TaskStatus::complete) return tstat;

  // with SMR/AMR post receives for fluxes of U, always post receives for fluxes of B
  // do not post receives for fluxes when stage < 0 (i.e. ICs)
  if (stage >= 0) {
    // with SMR/AMR, post receives for fluxes of U
    if (pmy_pack->pmesh->multilevel) {
      tstat = pbval_u->InitFluxRecv(nmhd+nscalars);
      if (tstat != TaskStatus::complete) return tstat;
    }
    // see the note in SendFlux
    if (pmy_pack->pmesh->flux_seam) {
      tstat = pbval_u->InitFluxSeamRecv(nmhd+nscalars);
      if (tstat != TaskStatus::complete) return tstat;
    }
    // post receives for fluxes of B, which are used even with uniform grids
    tstat = pbval_b->InitFluxRecv(3);
    if (tstat != TaskStatus::complete) return tstat;
  }

  // with orbital advection post receives for U and B
  if (porb_u != nullptr) {
    // only execute when (last stage) AND (3D OR 2d_r_phi)
    if ((stage == pdrive->nexp_stages) &&
        (pmy_pack->pmesh->three_d || porb_u->shearing_box_r_phi)) {
      tstat = porb_u->InitRecv();
      if (tstat != TaskStatus::complete) return tstat;
      tstat = porb_b->InitRecv();
      if (tstat != TaskStatus::complete) return tstat;
    }
  }

  // with shearing box boundaries caluclate x2-distance x1-boundaries have sheared and
  // with MPI post receives for U and B
  if (psbox_u != nullptr) {
    // only execute when (3D OR 2d_r_phi)
    if (pmy_pack->pmesh->three_d || psbox_u->shearing_box_r_phi) {
      Real time = pmy_pack->pmesh->time;
      if (stage == pdrive->nexp_stages) {
        time += pmy_pack->pmesh->dt;
      }
      tstat = psbox_u->InitRecv(time);
      if (tstat != TaskStatus::complete) return tstat;
      tstat = psbox_b->InitRecv(time);
      if (tstat != TaskStatus::complete) return tstat;
    }
  }

  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::CopyCons
//! \brief Simple task list function that copies u0 --> u1, and b0 --> b1 in first stage

TaskStatus MHD::CopyCons(Driver *pdrive, int stage) {
  if (stage == 1) {
    Kokkos::deep_copy(DevExeSpace(), u1, u0);
    Kokkos::deep_copy(DevExeSpace(), b1.x1f, b0.x1f);
    Kokkos::deep_copy(DevExeSpace(), b1.x2f, b0.x2f);
    Kokkos::deep_copy(DevExeSpace(), b1.x3f, b0.x3f);
  }
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::Fluxes
//! \brief Wrapper task list function that calls everything necessary to compute fluxes
//! of conserved variables

TaskStatus MHD::Fluxes(Driver *pdrive, int stage) {
  // the next ConToPrim follows an update; a change of this stage's state
  // reaches the end of the step with the weight prod_{s > stage} gam0[s] (the 2S
  // register update u0 = gam0 u0 + gam1 u1 + ...; u1 is the step-start state)
  if (dual.any) {
    dual.armed = true;   // (the audit splits update / refresh by it; selection needs on)
    dual.wst = 1.0;
    for (int s = stage + 1; s <= pdrive->nexp_stages; ++s) dual.wst *= pdrive->gam0[s-1];
  }
  if (use_wellbalance_static_reconst_perturb) {
    RemoveWbVar(w0wb,w0);
  }
  // select which calculate_flux function to call based on rsolver_method
  if (rsolver_method == MHD_RSolver::advect) {
    CalculateFluxes<MHD_RSolver::advect>(pdrive, stage);
  } else if (rsolver_method == MHD_RSolver::llf) {
    CalculateFluxes<MHD_RSolver::llf>(pdrive, stage);
  } else if (rsolver_method == MHD_RSolver::hlle) {
    CalculateFluxes<MHD_RSolver::hlle>(pdrive, stage);
  } else if (rsolver_method == MHD_RSolver::hlld) {
    CalculateFluxes<MHD_RSolver::hlld>(pdrive, stage);
  } else if (rsolver_method == MHD_RSolver::lhlld) {
    CalculateFluxes<MHD_RSolver::lhlld>(pdrive, stage);
  } else if (rsolver_method == MHD_RSolver::llf_sr) {
    CalculateFluxes<MHD_RSolver::llf_sr>(pdrive, stage);
  } else if (rsolver_method == MHD_RSolver::hlle_sr) {
    CalculateFluxes<MHD_RSolver::hlle_sr>(pdrive, stage);
  } else if (rsolver_method == MHD_RSolver::llf_gr) {
    CalculateFluxes<MHD_RSolver::llf_gr>(pdrive, stage);
  } else if (rsolver_method == MHD_RSolver::hlle_gr) {
    CalculateFluxes<MHD_RSolver::hlle_gr>(pdrive, stage);
  }

  if (sp_seam_mhd && pbval_us != nullptr) SpWrapUct();
  // Call FOFC if necessary. It must run on the RIEMANN fluxes ALONE, before any
  // additive correction (diffusion, gravity flux, the well-balanced flux removal, and
  // the resistive fluxes in MHD): the published algorithm forms the trial update from
  // the Riemann fluxes only, and the fallback is meant to replace that flux, with the
  // corrections then applied on top of the first-order flux.
  if (use_fofc) {
    FOFC(pdrive, stage);
  } else if (pmy_pack->pcoord->is_general_relativistic) {
    if (pmy_pack->pcoord->coord_data.bh_excise) {
      FOFC(pdrive, stage);
    }
  }
  // conducting walls: no Riemann mass / energy flux through the wall (see the function)
  if ((wall_conducting == 2 && any_reflect_face) || wall_conducting_ix1) {
    WallFluxZero(wall_conducting == 2 && any_reflect_face, wall_conducting_ix1);
  }

  // Restore the FULL primitives before any operator that reads them as a physical
  // state -- see the same note in Hydro::Fluxes. The deviation form is for the Riemann
  // reconstruction (and for FOFC, which adds the background back itself); conduction,
  // viscosity and resistivity all need the real state.
  if (use_wellbalance_static_reconst_perturb) AddWbVar(w0wb,w0);

  // Add diffusive fluxes
  if (pcond != nullptr) {
    // the angular cap (<mhd>/rad_cap_ang) needs the step it is capping, and the angular
    // fluxes are formed here, before the RK update ever sees beta_dt. Without this the
    // cap reads beta_dt = 0, every face stiffness comes out zero and the cap is silently
    // inert -- while NewTimeStep has already dropped dt2/dt3 on the strength of it.
    pcond->stage_beta_dt = (stage >= 1)
        ? (pdrive->beta[stage-1])*(pmy_pack->pmesh->dt) : 0.0;
    pcond->AddHeatFluxes(w0, peos->eos_data, uflx);
  }
  if (pvisc != nullptr) {
    pvisc->AddViscousFluxes(w0, peos->eos_data, uflx);
  }
  if ((presist != nullptr) && (peos->eos_data.is_ideal)) {
    if (!presist->use_rkg_sts) presist->AddResistiveFluxes(b0, bcc0, uflx);
  }

  if (use_etotgrav) {
    AddGravFlux(phi0,uflx);
  }
  if (use_wellbalance_static) {
    RemoveWbFlux(pfacewb,uflx);
  }
  // the problem generator's flux hook (as Hydro::Fluxes; e.g. star_vet's StarWallFlux)
  if (pmy_pack->pmesh->pgen->user_hydro_flux_func != nullptr) {
    (pmy_pack->pmesh->pgen->user_hydro_flux_func)(pmy_pack->pmesh);
  }

  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::SendFlux
//! \brief Wrapper task list function to pack/send restricted values of fluxes of
//! conserved variables at fine/coarse boundaries

TaskStatus MHD::SendFlux(Driver *pdrive, int stage) {
  TaskStatus tstat = TaskStatus::complete;
  if (wrap_check) WrapCheck(false);
  // Only execute BoundaryValues function with SMR/SMR
  if (pmy_pack->pmesh->multilevel)  {
    tstat = pbval_u->PackAndSendFluxCC(uflx);
  }
  // On the cubed sphere, reconcile the flux through a PANEL SEAM instead. A seam face is
  // one physical face held by two panels, each computing its own flux there from
  // interpolated ghosts; without this the update does not telescope across a seam and
  // mass and energy drift secularly. This is the cell-centred counterpart of the seam
  // EMF exchange that already makes the field single-valued. Mutually exclusive with the
  // above: refinement and the cubed sphere cannot both be on.
  if (pmy_pack->pmesh->flux_seam) {
    tstat = pbval_u->PackAndSendFluxSeamCC(uflx);
  }
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::RecvFlux
//! \brief Wrapper task list function to recv/unpack restricted values of fluxes of
//! conserved variables at fine/coarse boundaries

TaskStatus MHD::RecvFlux(Driver *pdrive, int stage) {
  TaskStatus tstat = TaskStatus::complete;
  // (layered: a pending layer exchange means the fluxes below are in already)
  LayerBV *play = pmy_pack->pmesh->play;
  const bool in = (play != nullptr && play->Pending());
  // Only execute BoundaryValues function with SMR/SMR
  if (pmy_pack->pmesh->multilevel && !in) {
    tstat = pbval_u->RecvAndUnpackFluxCC(uflx);
    if (tstat != TaskStatus::complete) return tstat;   // (the seam's average after it)
  }
  // see the note in SendFlux
  if (pmy_pack->pmesh->flux_seam && !in) {
    tstat = pbval_u->RecvAndUnpackFluxSeamCC(uflx);
  }
  // layered: the coarse interface faces once those are in (exactly one layer exchange
  // per stage on every rank), progressing across the task list's sweeps
  // (mesh_layers.hpp; stage 0: a direct call, blocking)
  if (tstat == TaskStatus::complete && play != nullptr &&
      !play->FixFlux(uflx.x1f, 0, -1, IM1, stage <= 0)) {
    return TaskStatus::incomplete;
  }
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskList MHD::MHDSrcTerms
//! \brief Wrapper task list function to apply source terms to conservative vars
//! Note source terms must be computed using only primitives (w0), as the conserved
//! variables (u0) have already been partially updated when this fn called.

TaskStatus MHD::MHDSrcTerms(Driver *pdrive, int stage) {
  Real beta_dt = (pdrive->beta[stage-1])*(pmy_pack->pmesh->dt);
  p_ledger::Mark(pmy_pack->pmesh, "flux");   // (no-op unless on)

  // Add physics source terms (must be computed from primitives)
  if (psrc != nullptr) psrc->ApplySrcTerms(w0, peos->eos_data,  beta_dt, u0);

  // Add shearing box source terms for CC MHD variables
  if (psbox_u != nullptr) psbox_u->SourceTermsCC(w0, bcc0, peos->eos_data, beta_dt, u0);

  // Add coordinate source terms in GR. Again, must be computed with only primitives.
  if (pmy_pack->pcoord->is_general_relativistic &&
      !pmy_pack->pcoord->is_dynamical_relativistic) {
    pmy_pack->pcoord->CoordSrcTerms(w0, bcc0, peos->eos_data, beta_dt, u0);
  } else if (pmy_pack->pcoord->is_dynamical_relativistic) {
    pmy_pack->pdyngr->AddCoordTerms(w0, bcc0, beta_dt, u0, pmy_pack->pmesh->mb_indcs.ng);
  }

  // Add coordinate source terms in curvi-linear grid. Again, must be computed with only
  // primitives.
  if (pmy_pack->pmesh->use_cubed_sphere) {
    pmy_pack->pcoord->SrcTermsGnomonicEquiangleMHD(w0, bcc0, wder, pwb, uflx,
                                                   peos->eos_data, beta_dt, u0);
  }
  if (pmy_pack->pmesh->use_spherical_polar) {
    pmy_pack->pcoord->SrcTermsSphericalPolarMHD(w0, bcc0, pwb, uflx,
                                                peos->eos_data, beta_dt, u0);
  }
  // <mhd>/am_transport | am_vector | frame_omega (hydro/hydro_am.cpp): the
  // MHD momentum flux carries the Maxwell stress; the CT field update is not touched
  if (pam != nullptr) {
    hydro::AmFluid fl{u0, u1, w0, wder, bcc0, uflx, peos->eos_data, true,
                      use_wellbalance_static, pwb};
    pam->Apply(pdrive, stage, beta_dt, fl);
  }

  // Add user source terms
  if (pmy_pack->pmesh->pgen->user_srcs) {
    (pmy_pack->pmesh->pgen->user_srcs_func)(pmy_pack->pmesh, beta_dt);
  }
  p_ledger::Mark(pmy_pack->pmesh, "usrc_rest");
  if (use_dfl) DflMomentum();   // (after every momentum source of the stage)

  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskList MHD::ImplicitConduction
//! \brief Wrapper task that applies the implicit radial radiative diffusion
//! (<mhd>/rad_implicit_x1). A no-op unless that flag is set; see
//! Conduction::ImplicitRadialUpdate for what it solves and why, and MagEnergyCC for how
//! the magnetic energy is taken out of the conserved state first. The MHD counterpart
//! of Hydro::ImplicitConduction, in the same place in the stage.

TaskStatus MHD::ImplicitConduction(Driver *pdrive, int stage) {
  if (pcond == nullptr) return TaskStatus::complete;
  if (!(pcond->rad_implicit_x1)) return TaskStatus::complete;
  if (stage < 1) return TaskStatus::complete;
  Real beta_dt = (pdrive->beta[stage-1])*(pmy_pack->pmesh->dt);
  pcond->ImplicitRadialUpdate(u0, peos->eos_data, beta_dt);
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskList MHD::ImplicitTransverseConduction
//! \brief Wrapper task that applies the implicit transverse radiative diffusion
//! (<mhd>/rad_implicit_ang). A no-op unless that flag is set; see
//! Conduction::ImplicitTransverseUpdate for what it solves and why. With
//! <mhd>/rad_sts_all it instead runs the UNIFIED operator over x1, x2 and x3 in one RKL1
//! loop (Conduction::StsConductionUpdate), and the radial task above does nothing.

TaskStatus MHD::ImplicitTransverseConduction(Driver *pdrive, int stage) {
  if (pcond == nullptr) return TaskStatus::complete;
  if (!(pcond->rad_implicit_ang)) return TaskStatus::complete;
  if (stage < 1) return TaskStatus::complete;
  Real beta_dt = (pdrive->beta[stage-1])*(pmy_pack->pmesh->dt);
  // <mhd>/rad_sts_once: ONE call per cycle, after the LAST stage and over the
  // FULL dt, instead of one per stage over beta_dt. An RKL1 super-step of tau costs
  // sqrt(tau) substages, so one call over dt is cheaper than two over dt/2 by ~30 %.
  // The splitting between this operator and the hydro is FIRST ORDER either way -- the
  // operator is not part of the RK right-hand side, so running it every stage does not
  // raise the order, it only halves the size of the first-order term.
  if (pcond->rad_sts_once) {
    if (stage != pdrive->nexp_stages) return TaskStatus::complete;
    beta_dt = pmy_pack->pmesh->dt;
  }
  // <mhd>/rad_sts_all replaces BOTH implicit conduction tasks with this one: the radial
  // task above is a no-op (rad_implicit_x1 is refused alongside it) and the RKL1 loop
  // here runs over all three directions at once. Same slot in the stage either way.
  if (pcond->rad_sts_all) {
    pcond->StsConductionUpdate(u0, peos->eos_data, beta_dt);
  } else {
    pcond->ImplicitTransverseUpdate(u0, peos->eos_data, beta_dt);
  }
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskList MHD::SendU_OA
//! \brief Wrapper task list function to pack/send data for orbital advection

TaskStatus MHD::SendU_OA(Driver *pdrive, int stage) {
  TaskStatus tstat = TaskStatus::complete;
  if (porb_u != nullptr) {
    // only execute when (last stage) AND (3D OR 2d_r_phi)
    if ((stage == pdrive->nexp_stages) &&
        (pmy_pack->pmesh->three_d || porb_u->shearing_box_r_phi)) {
      tstat = porb_u->PackAndSendCC(u0);
    }
  }
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskList MHD::RecvU_OA
//! \brief Wrapper task list function to recv/unpack data for orbital advection

TaskStatus MHD::RecvU_OA(Driver *pdrive, int stage) {
  TaskStatus tstat = TaskStatus::complete;
  if (porb_u != nullptr) {
    // only execute when (last stage) AND (3D OR 2d_r_phi)
    if ((stage == pdrive->nexp_stages) &&
        (pmy_pack->pmesh->three_d || porb_u->shearing_box_r_phi)) {
      tstat = porb_u->RecvAndUnpackCC(u0, recon_method);
    }
  }
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::RestrictU
//! \brief Wrapper task list function to restrict conserved vars

TaskStatus MHD::RestrictU(Driver *pdrive, int stage) {
  // Only execute Mesh function with SMR/AMR
  if (pmy_pack->pmesh->multilevel) {
    pmy_pack->pmesh->pmr->RestrictCC(u0, coarse_u0);
  }
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::SendU
//! \brief Wrapper task list function to pack/send cell-centered conserved variables

TaskStatus MHD::SendU(Driver *pdrive, int stage) {
  if (rkg_skip_u) return TaskStatus::complete;
  TaskStatus tstat = pbval_u->PackAndSendCC(u0, coarse_u0);
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::RecvU
//! \brief Wrapper task list function to receive/unpack cell-centered conserved variables

TaskStatus MHD::RecvU(Driver *pdrive, int stage) {
  if (rkg_skip_u) return TaskStatus::complete;
  TaskStatus tstat = pbval_u->RecvAndUnpackCC(u0, coarse_u0);
  // a u0 refresh; the next ConToPrim takes the split_bval_fast snapshot
  if (sbf_on && tstat == TaskStatus::complete) {sbf_want = true; sbf_valid = false;}
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskList MHD::SendU_Shr
//! \brief Wrapper task list function to pack/send data for shearing box boundaries

TaskStatus MHD::SendU_Shr(Driver *pdrive, int stage) {
  TaskStatus tstat = TaskStatus::complete;
  if (psbox_u != nullptr) {
    // only execute when (3D OR 2d_r_phi)
    if (pmy_pack->pmesh->three_d || psbox_u->shearing_box_r_phi) {
      tstat = psbox_u->PackAndSendCC(u0, recon_method);
    }
  }
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskList MHD::RecvU_Shr
//! \brief Wrapper task list function to recv/unpack data for shearing box boundaries
//! Orbital remap is performed in this step.

TaskStatus MHD::RecvU_Shr(Driver *pdrive, int stage) {
  TaskStatus tstat = TaskStatus::complete;
  if (psbox_u != nullptr) {
    // only execute when (3D OR 2d_r_phi)
    if (pmy_pack->pmesh->three_d || psbox_u->shearing_box_r_phi) {
      tstat = psbox_u->RecvAndUnpackCC(u0);
    }
  }
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskList MHD::EField
//! \brief Wrapper task list function to compute electric field

TaskStatus MHD::EField(Driver *pdrive, int stage) {
  // Use CT to compute corner E
  CornerE(pdrive, stage);
  // conducting walls : the IDEAL tangential edge EMF on reflect faces
  // (<mhd>/wall_conducting = full) and on the dhj conducting user wall
  if ((wall_conducting == 2 && any_reflect_face) || wall_conducting_ix1) {
    WallEmfZero(efld, wall_conducting == 2 && any_reflect_face, wall_conducting_ix1);
  }

  // Add resistive electric field (if needed)
  if (presist != nullptr) {
    if (!presist->use_rkg_sts) {
      presist->AddResistiveEMFs(b0, efld);
      // CornerE averaged E_r azimuthally at the pole BEFORE the resistive EMF went in, so
      // the resistive part at the axis is still un-averaged. Re-apply it (idempotent on
      // the ideal part it already covered). See mesh.hpp.
      if (pmy_pack->pmesh->use_polar_boundary &&
          pmy_pack->pmesh->use_polar_average_eresist) {
        PolarAzimuthalAverageEr();
      }
    }
  }
  // TODO(@user): Add more resistive effects here

  if (psbox_b != nullptr) {
    // only execute when (2D)
    if (pmy_pack->pmesh->two_d) {
      psbox_b->SourceTermsFC(b0, efld);
    }
  }
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::SendE
//! \brief Wrapper task list function to pack/send fluxes of magnetic fields
//! (i.e. edge-centered electric field E) at MeshBlock boundaries. This is performed both
//! at MeshBlock boundaries at the same level (to keep magnetic flux in-sync on different
//! MeshBlocks), and at fine/coarse boundaries with SMR/AMR using restricted values of E.

TaskStatus MHD::SendE(Driver *pdrive, int stage) {
  TaskStatus tstat = TaskStatus::complete;
  if (wrap_check) WrapCheck(true);
  tstat = pbval_b->PackAndSendFluxFC(efld);
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::RecvE
//! \brief Wrapper task list function to recv/unpack fluxes of magnetic fields
//! (i.e. edge-centered electric field E) at MeshBlock boundaries

TaskStatus MHD::RecvE(Driver *pdrive, int stage) {
  // (layered: as Hydro::RecvU)
  LayerBV *play = pmy_pack->pmesh->play;
  TaskStatus tstat = (play != nullptr && play->Pending()) ? TaskStatus::complete
                     : pbval_b->RecvAndUnpackFluxFC(efld);
  if (tstat == TaskStatus::complete && play != nullptr && !play->FixEMF(efld, stage <= 0)) {
    return TaskStatus::incomplete;
  }
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskList MHD::SendB_OA
//! \brief Wrapper task list function to pack/send data for orbital advection

TaskStatus MHD::SendB_OA(Driver *pdrive, int stage) {
  TaskStatus tstat = TaskStatus::complete;
  if (porb_b != nullptr) {
    // only execute when (last stage) AND (3D OR 2d_r_phi)
    if ((stage == pdrive->nexp_stages) &&
        (pmy_pack->pmesh->three_d || porb_b->shearing_box_r_phi)) {
      tstat = porb_b->PackAndSendFC(b0);
    }
  }
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskList MHD::RecvB_OA
//! \brief Wrapper task list function to recv/unpack data for orbital advection

TaskStatus MHD::RecvB_OA(Driver *pdrive, int stage) {
  TaskStatus tstat = TaskStatus::complete;
  if (porb_b != nullptr) {
    // only execute when (last stage) AND (3D OR 2d_r_phi)
    if ((stage == pdrive->nexp_stages) &&
        (pmy_pack->pmesh->three_d || porb_b->shearing_box_r_phi)) {
      tstat = porb_b->RecvAndUnpackFC(b0, recon_method);
    }
  }
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::SendB
//! \brief Wrapper task list function to pack/send face-centered magnetic fields

TaskStatus MHD::SendB(Driver *pdrive, int stage) {
  TaskStatus tstat = pbval_b->PackAndSendFC(b0, coarse_b0);
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::RecvB
//! \brief Wrapper task list function to recv/unpack face-centered magnetic fields

TaskStatus MHD::RecvB(Driver *pdrive, int stage) {
  // layered mesh: the face field across the interfaces, then the cells (their
  // positivity test takes the new ghost field); as Hydro::RecvU, the cells' exchange
  // pending: the face field is done
  LayerBV *play = pmy_pack->pmesh->play;
  TaskStatus tstat = (play != nullptr && play->Pending()) ? TaskStatus::complete
                     : pbval_b->RecvAndUnpackFC(b0, coarse_b0);
  if (tstat == TaskStatus::complete && play != nullptr) {
    if (!play->Pending(LayerBV::kCC) && !play->FillFC(b0, stage <= 0)) {
      return TaskStatus::incomplete;
    }
    if (!play->FillCC(u0, &b0, (nmhd > 4) ? IEN : -1, use_etotgrav ? &phicc0 : nullptr,
                      0, -1, true, IM1, stage <= 0)) {
      return TaskStatus::incomplete;
    }
    if (pbval_uw != nullptr) {
      LayerBV::SeamCorners(pbval_uw, u0, coarse_u0, pbval_bw, &b0, &coarse_b0);
    }
  }
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskList MHD::SendB_Shr
//! \brief Wrapper task list function to pack/send data for shearing box boundaries

TaskStatus MHD::SendB_Shr(Driver *pdrive, int stage) {
  TaskStatus tstat = TaskStatus::complete;
  if (psbox_b != nullptr) {
    // only execute when (3D OR 2d_r_phi)
    if (pmy_pack->pmesh->three_d || psbox_b->shearing_box_r_phi) {
      tstat = psbox_b->PackAndSendFC(b0, recon_method);
    }
  }
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskList MHD::RecvB_Shr
//! \brief Wrapper task list function to recv/unpack data for shearing box boundaries
//! Orbital remap is performed in this step.

TaskStatus MHD::RecvB_Shr(Driver *pdrive, int stage) {
  TaskStatus tstat = TaskStatus::complete;
  if (psbox_b != nullptr) {
    // only execute when (3D OR 2d_r_phi)
    if (pmy_pack->pmesh->three_d || psbox_b->shearing_box_r_phi) {
      tstat = psbox_b->RecvAndUnpackFC(b0);
    }
  }
  return tstat;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::ApplyPhysicalBCs
//! \brief Wrapper task list function to call funtions that set physical and user BCs

TaskStatus MHD::ApplyPhysicalBCs(Driver *pdrive, int stage) {
  // do not apply BCs if domain is strictly periodic
  if (pmy_pack->pmesh->strictly_periodic) return TaskStatus::complete;

  // physical BCs
  // with etotgrav the copy BCs re-reference rho*Phi to the ghost's own potential
  pbval_u->HydroBCs((pmy_pack), (pbval_u->u_in), u0,
                    use_etotgrav ? phicc0 : DvceArray4D<Real>());
  pbval_b->BFieldBCs((pmy_pack), (pbval_b->b_in), b0);

  // user BCs
  if (pmy_pack->pmesh->pgen->user_bcs) {
    (pmy_pack->pmesh->pgen->user_bcs_func)(pmy_pack->pmesh);
  }
  // x_e / floor tracer radial ghosts at physical x1 boundaries (the BCs
  // above set the MHD variables only); no-op without tracers
  TracerX1Ghosts(false);

  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskList MHD::Prolongate
//! \brief Wrapper task list function to prolongate conserved (or primitive) variables
//! at fine/coarse bundaries with SMR/AMR

TaskStatus MHD::Prolongate(Driver *pdrive, int stage) {
  if (pmy_pack->pmesh->multilevel) {  // only prolongate with SMR/AMR
    pbval_u->FillCoarseInBndryCC(u0, coarse_u0);
    pbval_b->FillCoarseInBndryFC(b0, coarse_b0);
    if (pmy_pack->pmesh->pmr->prolong_prims) {
      pbval_u->ConsToPrimCoarseBndry(coarse_u0, coarse_b0, coarse_w0);
      pbval_u->ProlongateCC(w0, coarse_w0);
      pbval_b->ProlongateFC(b0, coarse_b0);
      pbval_u->PrimToConsFineBndry(w0, b0, u0);
    } else {
      pbval_u->ProlongateCC(u0, coarse_u0);
      pbval_b->ProlongateFC(b0, coarse_b0);
    }
  }
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn void MHD::RTOpSplitBvals
//! \brief the MHD twin of Hydro::RTOpSplitBvals: a complete synchronous ghost-zone update
//! of u0 after an operator that ran outside the stage's own communication window (the
//! split source of RTStrangSplit), then ConToPrim. The split source changes u0 only;
//! b0 is untouched, so only u0 is exchanged. ApplyPhysicalBCs and Prolongate also
//! refill the b0 ghosts from the unchanged b0, which gives the same values again.

void MHD::RTOpSplitBvals() {
  // <mhd>/split_bval_fast: u0(IEN) alone when SplitBvalFastOK proves it exact
  const bool fast = sbf_on && SplitBvalFastOK();
  const int vm = fast ? (1 << IEN) : 0;
  if (sbf_on) {
    if (fast) {++sbf_nfast;} else {++sbf_nfull;}
  }
  while (pbval_u->InitRecv(nmhd+nscalars, vm) != TaskStatus::complete) {}
  if (pmy_pack->pmesh->multilevel) {
    pmy_pack->pmesh->pmr->RestrictCC(u0, coarse_u0);
  }
  while (pbval_u->PackAndSendCC(u0, coarse_u0, -1, -1, vm) != TaskStatus::complete) {}
  while (pbval_u->RecvAndUnpackCC(u0, coarse_u0, -1, -1, vm) != TaskStatus::complete) {}
  if (pmy_pack->pmesh->play != nullptr) {   // (layered: the interface ghosts, blocking)
    pmy_pack->pmesh->play->FillCC(u0, &b0, (nmhd > 4) ? IEN : -1,
                                  use_etotgrav ? &phicc0 : nullptr, 0, -1, true, IM1);
    if (pbval_uw != nullptr) {
      LayerBV::SeamCorners(pbval_uw, u0, coarse_u0, nullptr, nullptr, nullptr);
    }
  }
  if (sbf_on) {sbf_want = true; sbf_valid = false;}
  (void) ApplyPhysicalBCs(nullptr, 0);
  (void) Prolongate(nullptr, 0);
  (void) ConToPrim(nullptr, 0);
  while (pbval_u->ClearSend() != TaskStatus::complete) {}
  while (pbval_u->ClearRecv() != TaskStatus::complete) {}
  return;
}

//----------------------------------------------------------------------------------------
//! \fn void MHD::EnableC2PTrack / C2PTrack
//! \brief floor bookkeeping of ConToPrim (see c2p_track in mhd.hpp and
//! utils/c2p_track.hpp). Enabled by a problem generator; c2p_acc is zeroed by its owner.

void MHD::EnableC2PTrack() {
  c2p_track::Enable(pmy_pack, c2p_acc, c2p_ref_e, c2p_ref_d);
  c2p_track = true;
}

void MHD::C2PTrack(Driver *pdrive, int stage, bool before) {
  if (before) {
    c2p_track::Before(pmy_pack, u0, c2p_ref_e, c2p_ref_d);
  } else {
    // the split radiation's own conversion runs from RTOpSplitBvals (no driver)
    const bool split = c2p_split || (pdrive == nullptr);
    if (c2p_wt_rkg >= 0.0) {
      c2p_track::After(pmy_pack, u0, c2p_ref_e, c2p_ref_d, c2p_acc, c2p_wt_rkg, split,
                       1.0);
    } else {
      c2p_track::After(pmy_pack, u0, c2p_ref_e, c2p_ref_d, c2p_acc,
                       c2p_track::Weight(pdrive, stage, split), split);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::RTStrangSplit
//! \brief ProblemGenerator::user_split_func on the MHD task list, with the semantics of
//! Hydro::RTStrangSplit: Strang halves (dt/2 in "before_timeintegrator", stage 0, and
//! dt/2 in "after_timeintegrator") or, with user_split_once, ONE call with the full cycle
//! dt after the last RK stage. pmesh->dt is the cycle dt in both lists.

TaskStatus MHD::RTStrangSplit(Driver *pdrive, int stage) {
  Mesh *pm = pmy_pack->pmesh;
  if (pm->pgen == nullptr || pm->pgen->user_split_func == nullptr) {
    return TaskStatus::complete;
  }
  if (pm->pgen->user_split_once) {
    if (stage == 0) return TaskStatus::complete;
    (pm->pgen->user_split_func)(pm, pm->dt);
    RTOpSplitBvals();
    return TaskStatus::complete;
  }
  (pm->pgen->user_split_func)(pm, 0.5*(pm->dt));
  RTOpSplitBvals();
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::ConToPrim
//! \brief Wrapper task list function to call ConsToPrim over entire mesh (including gz)

TaskStatus MHD::ConToPrim(Driver *pdrive, int stage) {
  if (sbf_on && sbf_want) SplitBvalSnap();
  if (c2p_track) C2PTrack(pdrive, stage, true);
  // (the floor ledger, EventCounters flr_*_v: the change's weight in the step)
  peos->flr_w = c2p_track::Weight(pdrive, stage, c2p_split || pdrive == nullptr);
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int &ng = indcs.ng;
  int n1m1 = indcs.nx1 + 2*ng - 1;
  int n2m1 = (indcs.nx2 > 1)? (indcs.nx2 + 2*ng - 1) : 0;
  int n3m1 = (indcs.nx3 > 1)? (indcs.nx3 + 2*ng - 1) : 0;
  // A restart that carried the internal energy (kEintRstMagic, pgen/pgen.hpp): the
  // frozen first conversion takes w0(IEN) from the file and hands u0(IEN) back exactly
  // as the file had it. Re-deriving the internal energy from the file's u0 goes through
  // (E - rho phi) + rho phi - rho phi with etotgrav, which is not the E - rho phi of the
  // straight run's last inversion; the restart then stopped being bitwise.
  // also the ideal-gas EOS (no derived state to freeze), see RstEint
  const bool eint_fix = c2p_eint_rst &&
                        (c2p_freeze_derived || !peos->eos_data.IsGeneral());
  DvceArray4D<Real> ekeep;
  if (eint_fix) {
    Kokkos::realloc(ekeep, eint_rst.extent(0), eint_rst.extent(1), eint_rst.extent(2),
                    eint_rst.extent(3));
    Kokkos::deep_copy(ekeep, Kokkos::subview(u0, std::make_pair(0,
                      static_cast<int>(eint_rst.extent(0))), static_cast<int>(IEN),
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  }
  if (use_etotgrav) {
    RemoveGravEtot(phicc0, u0, 0, n1m1, 0, n2m1, 0, n3m1);
  }
  if (dual.any) dual.Pre(pmy_pack, u0);
  // remembered across the branch below because the cubed-sphere half of the inversion,
  // which owns the cache on that grid, has to be frozen by the SAME call
  const bool frozen = c2p_freeze_derived;
  if (c2p_freeze_derived) {
    // the first conversion of a RESTARTED run under a general EOS: the temperature and
    // the derived (p, Gamma_1) came out of the restart file and must survive this call
    // untouched, or the restart is not a bitwise continuation. One call only.
    static_cast<GeneralMHD*>(peos)->ConsToPrimFrozen(u0, b0, w0, bcc0,
                                                     0, n1m1, 0, n2m1, 0, n3m1);
    c2p_freeze_derived = false;
  } else {
    peos->ConsToPrim(u0, b0, w0, bcc0, false, 0, n1m1, 0, n2m1, 0, n3m1);
  }

  // On the cubed sphere the conserved momentum is COVARIANT on a non-orthogonal tangent
  // basis, and the cell-centred field as ConsToPrim averages it is a triple of
  // non-orthogonal face-normal components. ConsToPrim cannot know either, so redo the
  // velocity, the field and the internal energy with the metric. This is the MHD
  // counterpart of the GnomonicEquiangleRaiseVel call in hydro_tasks.cpp.
  if (pmy_pack->pmesh->use_cubed_sphere) {
    if (frozen) {
      // ...and on this grid THIS routine, not ConsToPrim, is what re-solves wtemp/wder
      // and re-applies the deferred floors, so the frozen conversion has to reach here
      // too or the cache the restart file restored is overwritten a moment later. See
      // coordinates/gnomonic_raisevel_frozen.cpp.
      pmy_pack->pcoord->GnomonicEquiangleRaiseVelMHDFrozen(u0, b0, bcc0, w0,
                                                           0, n1m1, 0, n2m1, 0, n3m1);
    } else {
      pmy_pack->pcoord->GnomonicEquiangleRaiseVelMHD(u0, b0, bcc0, w0, peos->eos_data,
                                                     wder, wtemp,
                                                     0, n1m1, 0, n2m1, 0, n3m1);
    }
  }
  // dual selection, floor audit / payment record, slot resync
  if (dual.any) dual.Post(pmy_pack, u0, w0, wder, wtemp, peos->eos_data);
  if (use_etotgrav) {
    AddGravEtot(phicc0, u0, 0, n1m1, 0, n2m1, 0, n3m1);
  }
  // <mhd>/top_ghost_prim_copy (bvals/top_ghost_prim_copy.hpp)
  if (top_ghost_prim_copy && diode_ox1) {
    TopGhostPrimCopy(pmy_pack, w0, wder, wtemp, peos->eos_data.IsGeneral());
  }
  if (eint_fix) {
    const int nmbe = static_cast<int>(eint_rst.extent(0));
    Kokkos::deep_copy(Kokkos::subview(w0, std::make_pair(0,nmbe), static_cast<int>(IEN),
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL), eint_rst);
    Kokkos::deep_copy(Kokkos::subview(u0, std::make_pair(0,nmbe), static_cast<int>(IEN),
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL), ekeep);
    eint_rst = DvceArray4D<Real>();
    c2p_eint_rst = false;
  }
  if (c2p_track) C2PTrack(pdrive, stage, false);
  p_ledger::Mark(pmy_pack->pmesh, "c2p");
  // z = local Saha on the first conversion of a fresh start or of a
  // restart whose file has no tracer (wtemp is valid here), before eta reads it
  if (xe_init_pending) {
    XeTracerUpdate(0.0, true);
    TracerX1Ghosts(true);
    xe_init_pending = false;
  }
  if (presist != nullptr) {
    if (presist->OhmicNeedsUpdate() && (!presist->use_rkg_sts || stage == 0)) {
      presist->SetResistivity(w0, peos->eos_data,
                              pmy_pack->pmesh->pgen->hot_jupiter_param.Rgas,
                              presist->eta_b, 0, n1m1, 0, n2m1, 0, n3m1);
    }
    if (presist->AmbipolarNeedsUpdate() && (!presist->use_rkg_sts || stage == 0)) {
      presist->SetAmbipolar(w0, peos->eos_data,
                            pmy_pack->pmesh->pgen->hot_jupiter_param.Rgas,
                            0, n1m1, 0, n2m1, 0, n3m1);
    }
  }
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::ClearSend
//! \brief Wrapper task list function that checks all MPI sends have completed. Used in
//! TaskList and in Driver::InitBoundaryValuesAndPrimitives
//! If stage=(last stage): clears U, B, Flx_U, Flx_B, U_OA, B_OA, U_Shr, BShr
//! If (last stage)>stage>=(0): clears U, B, Flx_U, Flx_B, U_Shr, B_Shr
//! If stage=(-1): clears U, B
//! If stage=(-4): clears U_Shr, B_Shr

TaskStatus MHD::ClearSend(Driver *pdrive, int stage) {
  TaskStatus tstat;
  if ((stage >= 0) || (stage == -1)) {
    // check sends of U complete
    TaskStatus tstat = pbval_u->ClearSend();
    if (tstat != TaskStatus::complete) return tstat;
    // check sends of B complete
    tstat = pbval_b->ClearSend();
    if (tstat != TaskStatus::complete) return tstat;
  }

  // with SMR/AMR check sends for fluxes of U complete. Always check sends of E complete
  // do not check flux send for ICs (stage < 0)
  if (stage >= 0) {
    // with SMR/AMR check sends of restricted fluxes of U complete
    // (and on the cubed sphere, the panel-seam flux sends: see Hydro::ClearSend)
    if (pmy_pack->pmesh->multilevel || pmy_pack->pmesh->flux_seam) {
      tstat = pbval_u->ClearFluxSend();
      if (tstat != TaskStatus::complete) return tstat;
    }
    // check sends of restricted fluxes of B complete even for uniform grids
    tstat = pbval_b->ClearFluxSend();
    if (tstat != TaskStatus::complete) return tstat;
  }

  // with orbital advection check sends for U and B complete
  // only execute when (shearing box defined) AND (last stage) AND (3D OR 2d_r_phi)
  if (porb_u != nullptr) {
    if ((stage == pdrive->nexp_stages) &&
        (pmy_pack->pmesh->three_d || porb_u->shearing_box_r_phi)) {
      tstat = porb_u->ClearSend();
      if (tstat != TaskStatus::complete) return tstat;
      tstat = porb_b->ClearSend();
      if (tstat != TaskStatus::complete) return tstat;
    }
  }

  // with shearing box boundaries check sends of U and B complete
  if (psbox_u != nullptr) {
    // only execute when (stage>=0 or -4) AND (3D OR 2d_r_phi)
    if (((stage >= 0) || (stage == -4)) &&
        (pmy_pack->pmesh->three_d || psbox_u->shearing_box_r_phi)) {
      tstat = psbox_u->ClearSend();
      if (tstat != TaskStatus::complete) return tstat;
      tstat = psbox_b->ClearSend();
      if (tstat != TaskStatus::complete) return tstat;
    }
  }

  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::ClearRecv
//! \brief Wrapper task list function that checks all MPI receives have completed. Used in
//! TaskList and in Driver::InitBoundaryValuesAndPrimitives
//! If stage=(last stage): clears U, B, Flx_U, Flx_B, U_OA, B_OA, U_Shr, BShr
//! If (last stage)>stage>=(0): clears U, B, Flx_U, Flx_B, U_Shr, B_Shr
//! If stage=(-1): clears U, B
//! If stage=(-4): clears U_Shr, B_Shr

TaskStatus MHD::ClearRecv(Driver *pdrive, int stage) {
  TaskStatus tstat;
  if ((stage >= 0) || (stage == -1)) {
    // check receives of U complete
    tstat = pbval_u->ClearRecv();
    if (tstat != TaskStatus::complete) return tstat;
    // check receives of B complete
    tstat = pbval_b->ClearRecv();
    if (tstat != TaskStatus::complete) return tstat;
  }

  // with SMR/AMR check recvs for fluxes of U complete. Always check recvs of E complete
  // do not check flux receives when stage < 0 (i.e. ICs)
  if (stage >= 0) {
    // with SMR/AMR check receives of restricted fluxes of U complete
    if (pmy_pack->pmesh->multilevel || pmy_pack->pmesh->flux_seam) {
      tstat = pbval_u->ClearFluxRecv();
      if (tstat != TaskStatus::complete) return tstat;
    }
    // with SMR/AMR check receives of restricted fluxes of B complete
    tstat = pbval_b->ClearFluxRecv();
    if (tstat != TaskStatus::complete) return tstat;
  }

  // with orbital advection check receives of U and B are complete
  if (porb_u != nullptr) {
    // only execute when (last stage) AND (3D OR 2d_r_phi)
    if ((stage == pdrive->nexp_stages) &&
        (pmy_pack->pmesh->three_d || porb_u->shearing_box_r_phi)) {
      tstat = porb_u->ClearRecv();
      if (tstat != TaskStatus::complete) return tstat;
      tstat = porb_b->ClearRecv();
      if (tstat != TaskStatus::complete) return tstat;
    }
  }

  // with shearing box boundaries check receives of U and B complete
  if (psbox_u != nullptr) {
    // only execute when (stage>=0 or -4) AND (3D OR 2d_r_phi)
    if (((stage >= 0) || (stage == -4)) &&
        (pmy_pack->pmesh->three_d || psbox_u->shearing_box_r_phi)) {
      tstat = psbox_u->ClearRecv();
      if (tstat != TaskStatus::complete) return tstat;
      tstat = psbox_b->ClearRecv();
      if (tstat != TaskStatus::complete) return tstat;
    }
  }

  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus MHD::RestrictB
//! \brief Wrapper function that restricts face-centered variables (magnetic field)

TaskStatus MHD::RestrictB(Driver *pdrive, int stage) {
  // Only execute Mesh function with SMR/AMR
  if (pmy_pack->pmesh->multilevel) {
    pmy_pack->pmesh->pmr->RestrictFC(b0, coarse_b0);
  }
  return TaskStatus::complete;
}

} // namespace mhd
