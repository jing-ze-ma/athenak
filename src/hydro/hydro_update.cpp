//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file hydro_update.cpp
//! \brief Performs explicit update of Hydro conserved variables (u0) for each stage of
//! the SSP RK integrators (e.g. RK1, RK2, RK3) implemented in AthenaK, using weighted
//! average and partial time step update of flux divergence. Source terms are added in
//! the HydroSrcTerms() function.

#include <utility>

#include "utils/eint_ledger.hpp"
#include <cstdlib>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "driver/driver.hpp"
#include "eos/eos.hpp"
#include "hydro.hpp"
#include "rad_vet/rad_vet.hpp"
#include "hydro/rk_update_shared.hpp"

namespace fluid {
//----------------------------------------------------------------------------------------
//! \fn void fluid::RKUpdateCore
//! \brief the explicit RK stage update u0 = gam0 u0 + gam1 u1 - beta dt
//! div(F) of the first nvar variables, ONE implementation for Hydro::RKUpdate and
//! MHD::RKUpdate (which keep their own hook: eint_ledger).

void RKUpdateCore(MeshBlockPack *pmy_pack, Driver *pdriver, const int stage,
                  const int nvar, const DvceFaceFld5D<Real> &uflx,
                  DvceArray5D<Real> &u0, const DvceArray5D<Real> &u1) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int ncells1 = indcs.nx1 + 2*(indcs.ng);
  bool &multi_d = pmy_pack->pmesh->multi_d;
  bool &three_d = pmy_pack->pmesh->three_d;

  Real &gam0 = pdriver->gam0[stage-1];
  Real &gam1 = pdriver->gam1[stage-1];
  Real beta_dt = (pdriver->beta[stage-1])*(pmy_pack->pmesh->dt);
  int nmb1 = pmy_pack->nmb_thispack - 1;
  auto u0_ = u0;
  auto u1_ = u1;
  auto flx1 = uflx.x1f;
  auto flx2 = uflx.x2f;
  auto flx3 = uflx.x3f;
  auto &mbsize = pmy_pack->pmb->mb_size;

  auto &use_cubed_sphere = pmy_pack->pmesh->use_cubed_sphere;
  auto &use_spherical_polar = pmy_pack->pmesh->use_spherical_polar;
  auto &cart_str1 = pmy_pack->pmesh->cart_str1;   // (the metric arrays: A_f/V)
  auto &volume = pmy_pack->pcoord->volume;
  auto &area1 = pmy_pack->pcoord->area.x1f;
  auto &area2 = pmy_pack->pcoord->area.x2f;
  auto &area3 = pmy_pack->pcoord->area.x3f;

  // hierarchical parallel loop that updates conserved variables to intermediate step
  // using weights and fractional time step appropriate to stages of time-integrator.
  // Vector inner loop used for good performance on cpus
  int scr_level = 0;
  size_t scr_size = ScrArray1D<Real>::shmem_size(ncells1);

  scr_level = TeamScratchLevel(scr_size, 0);
  par_for_outer("h_update",DevExeSpace(),scr_size,scr_level,0,nmb1,0,nvar-1,ks,ke,js,je,
  KOKKOS_LAMBDA(TeamMember_t member, const int m, const int n, const int k, const int j) {
    ScrArray1D<Real> divf(member.team_scratch(scr_level), ncells1);

    if (use_cubed_sphere || use_spherical_polar || cart_str1) {
        // compute dF1/dx1
        par_for_inner(member, is, ie, [&](const int i) {
          divf(i) = (flx1(m,n,k,j,i+1)*area1(m,k,j,i+1)
                     - flx1(m,n,k,j,i)*area1(m,k,j,i))/volume(m,k,j,i);
        });
        member.team_barrier();

        // Add dF2/dx2
        // Fluxes must be summed in pairs to symmetrize round-off error in each dir
        if (multi_d) {
          par_for_inner(member, is, ie, [&](const int i) {
            divf(i) += (flx2(m,n,k,j+1,i)*area2(m,k,j+1,i)
                        - flx2(m,n,k,j,i)*area2(m,k,j,i))/volume(m,k,j,i);
          });
          member.team_barrier();
        }

        // Add dF3/dx3
        // Fluxes must be summed in pairs to symmetrize round-off error in each dir
        if (three_d) {
          par_for_inner(member, is, ie, [&](const int i) {
            divf(i) += (flx3(m,n,k+1,j,i)*area3(m,k+1,j,i)
                        - flx3(m,n,k,j,i)*area3(m,k,j,i))/volume(m,k,j,i);
          });
          member.team_barrier();
        }

    } else {
    // compute dF1/dx1
    par_for_inner(member, is, ie, [&](const int i) {
      divf(i) = (flx1(m,n,k,j,i+1) - flx1(m,n,k,j,i))/mbsize.d_view(m).dx1;
    });
    member.team_barrier();

    // Add dF2/dx2
    // Fluxes must be summed in pairs to symmetrize round-off error in each dir
    if (multi_d) {
      par_for_inner(member, is, ie, [&](const int i) {
        divf(i) += (flx2(m,n,k,j+1,i) - flx2(m,n,k,j,i))/mbsize.d_view(m).dx2;
      });
      member.team_barrier();
    }

    // Add dF3/dx3
    // Fluxes must be summed in pairs to symmetrize round-off error in each dir
    if (three_d) {
      par_for_inner(member, is, ie, [&](const int i) {
        divf(i) += (flx3(m,n,k+1,j,i) - flx3(m,n,k,j,i))/mbsize.d_view(m).dx3;
      });
      member.team_barrier();
    }
    }

    par_for_inner(member, is, ie, [&](const int i) {
      u0_(m,n,k,j,i) = gam0*u0_(m,n,k,j,i) + gam1*u1_(m,n,k,j,i) - beta_dt*divf(i);
    });
  });
}

//----------------------------------------------------------------------------------------
//! \fn void fluid::KinematicFlux
//! \brief evolution = kinematic, the gas keeps its velocity (Driver::kin_mom): no
//! momentum flux from the advect solver (called before the conduction and viscous
//! fluxes, which add to it and act)

void KinematicFlux(Driver *pdriver, DvceFaceFld5D<Real> &uflx) {
  if (!pdriver->kin_mom) return;
  const auto im = std::make_pair(static_cast<int>(pdriver->kin_hold ? IDN : IM1),
                                 static_cast<int>(IM3) + 1);
  auto al = Kokkos::ALL;
  for (auto *f : {&uflx.x1f, &uflx.x2f, &uflx.x3f}) {
    Kokkos::deep_copy(DevExeSpace(), Kokkos::subview(*f, al, im, al, al, al), 0.0);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void fluid::KinematicMomentum
//! \brief evolution = kinematic: the velocity is the stage's mean of the registers' (gam0
//! and the rest, 1 - gam0: rk2, rk3 gam1) plus what viscosity adds, while the density is
//! advected.  After RKUpdateCore u0's momenta are gam0 (rho v)_0 + gam1 (rho v)_1 - beta
//! dt div(viscous flux), rho_0 = w0's: now rho (v_mean - beta dt div(flux)/rho_0), rho
//! after the update.  Any basis (Cartesian, spherical polar, cubed sphere), as no
//! component is moved to another cell

void KinematicMomentum(MeshBlockPack *pmy_pack, Driver *pdriver, const int stage,
                       const DvceArray5D<Real> &w0, DvceArray5D<Real> &u0,
                       const DvceArray5D<Real> &u1) {
  if (!pdriver->kin_mom) return;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const Real gam0 = pdriver->gam0[stage-1], gam1 = pdriver->gam1[stage-1];
  auto w = w0;
  auto u = u0;
  auto uo = u1;
  par_for("kin_mom", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, indcs.ks, indcs.ke,
          indcs.js, indcs.je, indcs.is, indcs.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real d0 = w(m,IDN,k,j,i), d1 = uo(m,IDN,k,j,i);
    if (!(d0 > 0.0) || d1 == 0.0) return;
    const Real c = (1.0 - gam0)*d0/d1 - gam1, q = u(m,IDN,k,j,i)/d0;
    for (int n = IM1; n <= IM3; ++n) {
      u(m,n,k,j,i) = q*(u(m,n,k,j,i) + c*uo(m,n,k,j,i));
    }
  });
}
}  // namespace fluid

namespace hydro {
//----------------------------------------------------------------------------------------
//! \fn void HydroStill
//! \brief TEST env TRK_STILL: the gas neither moves nor changes its density, only light and
//! heat go on in the same time formula: no fluxes, no momentum in either register (its kinetic
//! energy goes with it); HydroSrcTerms adds nothing

static void HydroStill(MeshBlockPack *pmy_pack, DvceFaceFld5D<Real> &uflx,
                       const DvceArray5D<Real> &w0, DvceArray5D<Real> &u0, DvceArray5D<Real> &u1) {
  for (auto *f : {&uflx.x1f, &uflx.x2f, &uflx.x3f}) {Kokkos::deep_copy(DevExeSpace(), *f, 0.0);}
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto w = w0;
  for (auto *q : {&u0, &u1}) {
    auto u = *q;
    par_for("hyd_still", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
            id.je, id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      // (m_a v^a: w0 is the state of u0, cubed sphere too)
      u(m,IEN,k,j,i) -= 0.5*(u(m,IM1,k,j,i)*w(m,IVX,k,j,i) + u(m,IM2,k,j,i)*w(m,IVY,k,j,i) +
                             u(m,IM3,k,j,i)*w(m,IVZ,k,j,i));
      u(m,IM1,k,j,i) = u(m,IM2,k,j,i) = u(m,IM3,k,j,i) = 0.0;
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn  void Hydro::Update
//  \brief Explicit RK update including flux divergence terms

TaskStatus Hydro::RKUpdate(Driver *pdriver, int stage) {
  if (stage == 1) {hostpump::early.Finish();}   // (the primitives' checkpoint)
  eint_ledger::Mark(pmy_pack->pmesh, "gap_pre");   // (no-op unless on)
  if (use_dfl) {DfloorFluxLimit(pdriver, stage);}   // (on the final fluxes)
  static const bool still = (std::getenv("TRK_STILL") != nullptr);
  if (still) {HydroStill(pmy_pack, uflx, w0, u0, u1);}
  if (rhof.size() > 0) {pmy_pack->pradvet->FaceSlip(pdriver, stage);}
  p_ledger::Stage(pmy_pack, pdriver->gam0[stage-1], pdriver->gam1[stage-1],
                  pdriver->beta[stage-1]*pmy_pack->pmesh->dt, stage, uflx, u1);
  fluid::RKUpdateCore(pmy_pack, pdriver, stage, nhydro + nscalars, uflx, u0, u1);
  fluid::KinematicMomentum(pmy_pack, pdriver, stage, w0, u0, u1);
  if (pmy_pack->pradvet != nullptr) pmy_pack->pradvet->PdvHydro(pdriver, stage);
  return TaskStatus::complete;
}
} // namespace hydro
