//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_tasks.cpp
//! \brief the workflow of <rad_vet>, read this file first: the task lists, and the
//! implicit stage solve (StageSolve) as a driver of named steps.
//!
//! One time step (Driver::Execute, driver.cpp):
//!   dt_retry checkpoint
//!   time_scheme = sdirk2 with a valid slope K1 (Time2Active):
//!     stage 1, 2: hydro stage -> Time2Stage (rad_vet_imex.cpp): Time2FormStage, then the
//!       implicit stage below with dt_sub = g dt; a failed one: Time2Restore, hydro again
//!   else, or a failed stage: BackwardEuler (rad_vet_imex.cpp), dt_sub = dt
//!   dt_retry (a solve raised dtr_fail: the cycle again) or ledgers, outputs
//! One implicit stage = the vet_* task lists (AssembleRadVetTasks):
//!   InitRecv -> Opacity -> StageSolve -> GasUpdate (floor caps, gas ghosts,
//!   primitives) -> ghosts of E, F
//! StageSolve:
//!   closure -> old vector, face coefficients -> first iterate
//!   passes: [closure, opacity] -> right-hand side, operator -> E -> gas T -> face F, gas
//!     momentum, drag -> settled?
//!   counts, verdict -> write-back -> verdict -> ray moments of the new state
//! Closure (rad_vet_closure*.cpp): predicted E, T -> rays (rays/ray_build.cpp,
//!   rays/lc_*) or its line in time -> cell closure and face sums -> fill, ghosts
//! Charts and file list: docs/vet_clean/WORKFLOW.md
//!
//!  called from: driver/driver.cpp, mhd/mhd_tasks.cpp, hydro/hydro_tasks.cpp,
//!  rad_vet_gas.cpp and others
//!  calls into: rad_vet_passes.cpp, rad_vet_facecoef.cpp, rad_vet_closure.cpp,
//!  rad_vet_flux.cpp (HrBooks) and others

#include <map>
#include <memory>
#include <string>

#include "athena.hpp"
#include "tasklist/task_list.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "driver/driver.hpp"
#include "pgen/pgen.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::AssembleRadVetTasks
//! \brief adds the rad_vet tasks to the vet_* task lists (called by AddPhysics)

void RadiationVet::AssembleRadVetTasks(std::map<std::string,
                                       std::shared_ptr<TaskList>> tl) {
  TaskID none(0);

  // "vet_before_stagen"
  id.irecv = tl["vet_before_stagen"]->AddTask(&RadiationVet::InitRecv, this, none);

  // "vet_stagen": clean stage solve, hydro inversion, ghost exchange of the moments
  id.closure = tl["vet_stagen"]->AddTask(&RadiationVet::StageTimers,this,none);
  id.opac    = tl["vet_stagen"]->AddTask(&RadiationVet::Opacity, this, id.closure);
  id.update  = tl["vet_stagen"]->AddTask(&RadiationVet::StageSolve, this, id.opac);
  id.c2p     = tl["vet_stagen"]->AddTask(&RadiationVet::GasUpdate,this,id.update);
  id.restu   = tl["vet_stagen"]->AddTask(&RadiationVet::RestrictU, this, id.c2p);
  id.sendu   = tl["vet_stagen"]->AddTask(&RadiationVet::SendU, this, id.restu);
  id.recvu   = tl["vet_stagen"]->AddTask(&RadiationVet::RecvU, this, id.sendu);
  id.bcs     = tl["vet_stagen"]->AddTask(&RadiationVet::ApplyPhysicalBCs,this,id.recvu);
  id.prol    = tl["vet_stagen"]->AddTask(&RadiationVet::Prolongate, this, id.bcs);
  // "vet_after_stagen"
  id.csend = tl["vet_after_stagen"]->AddTask(&RadiationVet::ClearSend, this, none);
  id.crecv = tl["vet_after_stagen"]->AddTask(&RadiationVet::ClearRecv, this, id.csend);
  return;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus RadiationVet::StageSolve
//! \brief the implicit solve of one stage (E in cells, F on faces, gas), as named steps:
//! closure -> old vector -> passes { rows, E, gas T, F and momentum } -> new state

TaskStatus RadiationVet::StageSolve(Driver *pdriver, int stage) {
  SolveBegin();             // arrays, direction sets, first faces (rad_vet_init.cpp)
  BindWorkVecs();           // work vectors over the rays' memory (rad_vet_memory.cpp)
  HrBooks(0);               // energy and momentum books (rad_vet_flux.cpp)
  cln_ysl = -1;             // (CsLateralStress: no sums of this solve's E yet)

  // 1. what the stage starts from
  StageClosure();           // D, h+-, face sums from the rays (rad_vet_closure.cpp)
  OldVector();              // E_old and gas + stage increments (rad_vet_rhs.cpp)
  const bool opu = PassCoefs();   // FirstPass: both, with its opacities and velocity
  if (!opu) KirchFaces();   // (held gas: the solver's depth as the lines')
  if (!opu) FaceCoefficients();   // chi_f, theta, thin share w (rad_vet_facecoef.cpp)
  GhostFill(cln_w, CLW_EO, 1);    // donors' E_old
  if (!opu) FaceBracket();  // gate q (rad_vet_facecoef.cpp)

  // 2. passes: Newton on the gas coupling, Picard on the lagged slopes and the closure
  //    (rad_vet_passes.cpp)
  SolvePass p = PassSetup();      // what is iterated, tolerances
  FirstPass();                    // first iterate, donors
  for (p.n = 0; p.n < p.nmax; ++p.n) {
    PassClosure(p);               // closure, opacity, donors of E_k
    PassRows(p);                  // right-hand side, operator (.._rhs, .._precond.cpp)
    if (!PassSolve(p)) break;     // E: BiCGStab, multigrid (rad_vet_solver.cpp)
    PassUpdate(p);                // gas T; F, momentum (rad_vet_newton.cpp, .._flux.cpp)
    if (PassSettled(p)) break;    // stop test
  }
  SolveEnd(p);                    // counts: realizability, E < 0
  VerdictSolve(p);                // unconverged: dt_retry, FATAL (rad_vet_verdict.cpp)

  // 3. the new state: face fluxes, E, cell fluxes, gas, stage slopes, L_z books
  UpdateState(p);                 // WriteBack (rad_vet_update.cpp)
  VerdictState(p);                // gas eint: t2_fail, dt_retry (rad_vet_verdict.cpp)
  if (!t2_fail && !dtr_fail) HrBooks(1);   // not a discarded try
  cln_xd_on = false;                // the donor q is of this solve's passes only

  // 4. ray moments of the new state, for the next closure (the extrapolation)
  // (time-dependent rays: HrTdAccept after the dt_retry check; here the steady start)
  if (!t2_fail && !cln_loc && (cln_insteady || t2_solve == VET_T2S_STAGE1)) {
    ClosureAfterSolve();   // stage 1: the set of ClosureIterate's sweep
  }
  if (!t2_fail && t2_solve == VET_T2S_STAGE2) vgd_tds2ok = true;
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus RadiationVet::InitRecv
//! \brief post non-blocking receives (with MPI) and reset boundary receive flags

TaskStatus RadiationVet::InitRecv(Driver *pdrive, int stage) {
  return pbval_u->InitRecv(VET_NVAR);
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus RadiationVet::RestrictU

TaskStatus RadiationVet::RestrictU(Driver *pdrive, int stage) {
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus RadiationVet::SendU

TaskStatus RadiationVet::SendU(Driver *pdrive, int stage) {
  return pbval_u->PackAndSendCC(u0, coarse_u0);
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus RadiationVet::RecvU

TaskStatus RadiationVet::RecvU(Driver *pdrive, int stage) {
  return pbval_u->RecvAndUnpackCC(u0, coarse_u0);
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus RadiationVet::ApplyPhysicalBCs

TaskStatus RadiationVet::ApplyPhysicalBCs(Driver *pdrive, int stage) {
  // do not apply BCs if domain is strictly periodic
  if (pmy_pack->pmesh->strictly_periodic) return TaskStatus::complete;

  pbval_u->RadVetBCs((pmy_pack), (pbval_u->u_in), u0, c_light, e_floor);

  // user BCs
  if (pmy_pack->pmesh->pgen->user_bcs) {
    (pmy_pack->pmesh->pgen->user_bcs_func)(pmy_pack->pmesh);
  }
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus RadiationVet::Prolongate

TaskStatus RadiationVet::Prolongate(Driver *pdrive, int stage) {
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus RadiationVet::ClearSend

TaskStatus RadiationVet::ClearSend(Driver *pdrive, int stage) {
  return pbval_u->ClearSend();
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus RadiationVet::ClearRecv

TaskStatus RadiationVet::ClearRecv(Driver *pdrive, int stage) {
  return pbval_u->ClearRecv();
}

//----------------------------------------------------------------------------------------
//! \fn TaskStatus RadiationVet::StageTimers
//! \brief first task of the stage chain: applies no clip

TaskStatus RadiationVet::StageTimers(Driver *pdrive, int stage) {
  // no clip: it would break energy and momentum conservation
  return TaskStatus::complete;
}

}  // namespace radvet
