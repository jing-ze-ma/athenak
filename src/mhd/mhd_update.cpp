//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file mhd_update.cpp
//! \brief Performs explicit update of MHD conserved variables (u0) for each stage of the
//! SSP RK integrators (e.g. RK1, RK2, RK3) implemented in AthenaK, using weighted average
//! and partial time update of flux divergence. Source terms are added in the
//! MHDSrcTerms() function.

#include "utils/host_pump.hpp"
#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "driver/driver.hpp"
#include "eos/eos.hpp"
#include "mhd.hpp"
#include "hydro/rk_update_shared.hpp"
#include "dyn_grmhd/dyn_grmhd.hpp"
#include "rad_vet/rad_vet.hpp"
#include "utils/p_ledger.hpp"

namespace mhd {
//----------------------------------------------------------------------------------------
//! \fn  void MHD::Update
//  \brief Explicit RK update including flux divergence terms (the stage
//  update itself is fluid::RKUpdateCore, shared with Hydro::RKUpdate)

TaskStatus MHD::RKUpdate(Driver *pdriver, int stage) {
  if (stage == 1) {hostpump::early.Finish();}   // (dt_retry_host, as Hydro::RKUpdate)
  if (use_dfl) {DfloorFluxLimit(pdriver, stage);}   // (on the final fluxes)
  if (rhof.size() > 0) {pmy_pack->pradvet->FaceSlip(pdriver, stage);}
  p_ledger::Stage(pmy_pack, pdriver->gam0[stage-1], pdriver->gam1[stage-1],
                  pdriver->beta[stage-1]*pmy_pack->pmesh->dt, stage, uflx, u1);
  fluid::RKUpdateCore(pmy_pack, pdriver, stage, nmhd + nscalars, uflx, u0, u1);
  fluid::KinematicMomentum(pmy_pack, pdriver, stage, w0, u0, u1);
  return TaskStatus::complete;
}
} // namespace mhd
