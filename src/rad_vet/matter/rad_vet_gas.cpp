//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_gas.cpp
//! \brief fluid side of the VET module: ghost exchange and inversion after a write of
//! the conserved fluid, near-floor gas cap.
//!
//!  called from: rad_vet_imex.cpp (FluidRefresh), rad_vet_steady.cpp (FluidRefresh),
//!  rad_vet_tasks.cpp (GasUpdate), rad_vet_update.cpp (FloorEkinBook)
//!  calls into: rad_vet_tasks.cpp, rad_vet_ledger.cpp (LzBook), rad_vet_newton.cpp,
//!  rad_vet_flux.cpp (FluxConeBook) and others

#include <math.h>

#include <cstdio>
#include <cstdlib>
#include <iostream>

#include "athena.hpp"
#include "globals.hpp"
#include "tasklist/task_list.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/cell_locations.hpp"
#include "coordinates/coordinates.hpp"
#include "coordinates/gnomonic_raisevel.hpp"
#include "driver/driver.hpp"
#include "eos/eos.hpp"
#include "eos/general_c2p_hyd.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_mergelat.hpp"
#include "mhd/mhd.hpp"
#include "pgen/pgen.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/matter/rad_vet_ekinpay.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_flux.hpp"
#include "utils/eint_ledger.hpp"
#include "utils/scratch_view.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn TaskStatus RadiationVet::GasUpdate
//! \brief refresh hydro ghost zones and primitives after the coupling wrote u0, once
//! per stage: the next hydro fluxes read ghost primitives, so ConToPrim alone would
//! leave stale ghosts (restrict, exchange, BCs as InitBoundaryValuesAndPrimitives).

TaskStatus RadiationVet::GasUpdate(Driver *pdrive, int stage) {
  Time2GasTime(pdrive, 2);   // sdirk2: the gas of the stage-1 solve at t^{n+1}
  // <hydro>/merge_lat_rad: radiation E, F of merged lateral groups -> group values
  {
    hydro::Hydro *phm = pmy_pack->phydro;
    if (phm != nullptr && phm->pmlat != nullptr && phm->pmlat->on && phm->pmlat->rad) {
      DvceArray4D<Real> nophi;
      phm->pmlat->Average(u0, VET_NVAR, VET_NVAR, 1, nophi, false);
    }
  }
  if (MlatSolve()) MlatMean(u0, VET_E);   // (round-off and the force work's rest)
  eint_ledger::Mark(pmy_pack->pmesh, "vet_ravg");
  if (!coupling || !gas_feedback || !fl_on) {
    FluxConeState();
    return TaskStatus::complete;
  }
  if (pmy_pack->pmesh->pgen->user_vetpost_func != nullptr) {
    (pmy_pack->pmesh->pgen->user_vetpost_func)(pmy_pack->pmesh);
  }
  eint_ledger::Mark(pmy_pack->pmesh, "vet_post");
  // skip on a failed solve (dt_retry discards it; inf/NaN would poison the counters)
  if (fcap_rho > 0.0 && !dtr_fail) {FloorGasCap();}
  FloorKick();
  FluxConeState();
  eint_ledger::Mark(pmy_pack->pmesh, "floorcap");
  FluidRefresh(pdrive);
  eint_ledger::Mark(pmy_pack->pmesh, "vet_c2p");
  return TaskStatus::complete;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FloorEkinBook
//! \brief floor_from_ekin (PDIVV (A)): the write-back's payments of gas raises from the
//! kinetic energy (EkinFloorPay, momentum change ekd): printed per solve and booked in
//! the fluid's FLOORMOM ledger (cause ekin)

void RadiationVet::FloorEkinBook(const DvceArray5D<Real> &ekd) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  Real n = 0.0;
  // (a flat range, as dfl_th)
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1;
  const int nji = id.nx2*nx1, nkji = id.nx3*nji;
  Kokkos::parallel_reduce("cln_ekpn", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          (nmb1 + 1)*nkji),
  KOKKOS_LAMBDA(const int idx, Real &nn) {
    const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/nx1;
    const int i = is + idx%nx1;
    if (ekd(m,0,k,j,i) != 0.0 || ekd(m,1,k,j,i) != 0.0
        || ekd(m,2,k,j,i) != 0.0) nn += 1.0;
  }, Kokkos::Sum<Real>(n));
  const Real ng = GlobalReduce(n, false);
  if (ng > 0.0 && global_variable::my_rank == 0) {
    std::printf("CLEAN FLOOREKIN cycle %d t2s %d: %.0f cells raised toward "
                "e(rho, tfloor) by their kinetic energy (floor_from_ekin)\n",
                pmy_pack->pmesh->ncycle, t2_solve, ng);
  }
  auto book = [&](auto *f) {
    if (f->dual.led && n > 0.0) f->dual.Book(pmy_pack, f->u0, f->peos->eos_data, ekd);
  };
  if (pmy_pack->phydro != nullptr) {book(pmy_pack->phydro);} else {book(pmy_pack->pmhd);}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FloorGasCap
//! \brief caps |v| of near-floor gas (rho < fcap_rho) after the implicit solve, on the
//! conserved state of the active cells (FluidRefresh follows): fast floor pockets would
//! else set the CFL dt.  No T cap: the implicit exchange holds T_gas at its own
//! (mixed-frame) equilibrium, and a cap to (E/a)^(1/4) would cut it in every thin cell.
//! The clipped kinetic energy goes to E_rad (energy conserved per cell); momentum is
//! removed. The cap acts in the cell's floor share s = dfloor/rho (the scale fs becomes
//! 1 - s (1 - fs)): pure floor gas all of it, dense gas none, continuous (no density
//! switch, as hydro vceil_phi).  floorcap_lz (default): the part that carries L_z is
//! kept; floorcap_lz = false: the L_z the cap removes is booked in the L_z ledger
//! (LzBook), none returned to other gas

void RadiationVet::FloorGasCap() {
  if (!fl_on) return;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie;
  const int js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  auto u0_ = u0;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto cnt_ = fcap_cnt;
  const Real rc = fcap_rho, vc = fcap_v, df = fl.eos.dfloor;
  const bool flz = fcap_lz, sph = pmy_pack->pmesh->use_spherical_polar;
  auto mbs = pmy_pack->pmb->mb_size;
  const int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  // the cubed sphere: the metric norm of the covariant m2, m3 (FloorCapMomentum)
  const bool cub = pmy_pack->pmesh->use_cubed_sphere;
  auto cosc = cub ? pmy_pack->pcoord->cos_cell : DvceArray3D<Real>("fcap_c",1,1,1);
  auto pnl = pmy_pack->pmb->mb_panel.d_view;
  // counters by the mesh cell volume, |dp| and L_z in the frame of y (CellVolume, LzArm)
  SolveArgs x = MakeArgs();
  // (floorcap_lz = false: the L_z the cap removes, booked in the L_z ledger, LzBook)
  const bool bk = !flz && cln_lzbook && cln_feedback;
  auto lzc = bk ? ScratchView<DvceArray4D<Real>>("fcap_lzc", nmb1 + 1, u0.extent_int(2),
                                                 u0.extent_int(3), u0.extent_int(4))
                : DvceArray4D<Real>();
  if (bk) Kokkos::deep_copy(DevExeSpace(), lzc, 0.0);
  auto sl = SlotScratch("cln_csl", 4);
  par_for("vet_floorcap", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real dd = uh(m,IDN,k,j,i);
    if (!(dd > 0.0 && dd < rc)) return;
    const Real wv = CellVolume(x, m, k, j, i);
    Real m1 = uh(m,IM1,k,j,i), m2 = uh(m,IM2,k,j,i), m3 = uh(m,IM3,k,j,i);
    const Real c = cub ? cosc(m,k,j) : 0.0;
    const Real pm[3] = {m1, m2, m3};
    Real f[3], msq, pf, rf;
    FloorCapMomentum(sph, cub, flz, pnl(m), mbs.d_view(m), c, i - is, j - js, k - ks, nx1,
                     nx2, nx3, pm, f, msq, pf, rf);
    const Real ekin = 0.5*msq/dd;
    Real etot = uh(m,IEN,k,j,i);
    Real erad = u0_(m,VET_E,k,j,i);
    if (vc > 0.0 && msq > SQR(vc*dd) && flz) {
      // (floorcap_lz: the part pf = m.phi_hat that carries L_z never scaled, EkinScale)
      Real fs;
      EkinScale(ekin, 0.5*pf*pf/dd, 0.5*vc*vc*dd, fs);
      fs = 1.0 - fmin(df/dd, 1.0)*(1.0 - fs);
      const Real dke = (1.0 - fs*fs)*(ekin - 0.5*pf*pf/dd);
      SlotAdd(sl, 2, m, k, j, i, (1.0 - fs)*sqrt(fmax(msq - pf*pf, 0.0))*wv);
      m1 = fs*(m1 - pf*f[0]) + pf*f[0];
      m2 = fs*(m2 - pf*f[1]) + pf*f[1];
      m3 = fs*(m3 - pf*f[2]) + pf*f[2];
      uh(m,IM1,k,j,i) = m1; uh(m,IM2,k,j,i) = m2; uh(m,IM3,k,j,i) = m3;
      etot -= dke;
      erad += dke;
      SlotAdd(sl, 0, m, k, j, i, 1.0);
      SlotAdd(sl, 1, m, k, j, i, dke*wv);
    } else if (vc > 0.0 && msq > SQR(vc*dd)) {
      const Real fs = 1.0 - fmin(df/dd, 1.0)*(1.0 - vc*dd/sqrt(msq));
      const Real dke = (1.0 - fs*fs)*ekin;
      // book the removed momentum |dp| V and its L_z
      Real p[3] = {m1, m2, m3};
      GasMomentum(x, uh, m, k, j, i, p);
      SlotAdd(sl, 2, m, k, j, i, (1.0 - fs)*sqrt(p[0]*p[0] + p[1]*p[1] + p[2]*p[2])*wv);
      SlotAdd(sl, 3, m, k, j, i, (1.0 - fs)*LzArm(x, m, k, j, i)*p[2]*wv);
      if (bk) lzc(m,k,j,i) = (1.0 - fs)*LzArm(x, m, k, j, i)*p[2]*wv;
      m1 *= fs; m2 *= fs; m3 *= fs;
      uh(m,IM1,k,j,i) = m1; uh(m,IM2,k,j,i) = m2; uh(m,IM3,k,j,i) = m3;
      etot -= dke;
      erad += dke;
      SlotAdd(sl, 0, m, k, j, i, 1.0);
      SlotAdd(sl, 1, m, k, j, i, dke*wv);
    }
    uh(m,IEN,k,j,i) = etot;
    u0_(m,VET_E,k,j,i) = erad;
  });
  SlotSum(sl, cnt_.d_view, 4);
  if (bk) {
    LzBook(GlobalSums(pmy_pack, "cln_lzsx", 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s, Real &) {
      s += lzc(m,k,j,i);
    })[0], false);
  }
  const int rep = fcap_report;
  const int cyc = pmy_pack->pmesh->ncycle;
  if (rep > 0 && (cyc % rep) == 0) {
    fcap_cnt.modify_device();
    fcap_cnt.sync_host();
    Real c[4];
    for (int n = 0; n < 4; ++n) c[n] = fcap_cnt.h_view(n);
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, c, 4, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> floorcap cycle " << cyc << " (cumulative, all calls): n_v "
                << c[0] << " dKE " << c[1] << " (erg, to E_rad)"
                << " momentum removed |dp| " << c[2] << " dL_z " << c[3] << std::endl;
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FloorKick
//! \brief <hydro|mhd>/dfloor_flux_limit: gas that the density floor holds keeps no more
//! of the light's momentum than of the gas stages' (DflMomentum, over the whole step).
//! Without it that gas ended each step at a dt, a the light's acceleration, which the next
//! step's first stage took away: first order in time

void RadiationVet::FloorKick() {
  if (dtr_fail || t2_fail) return;   // (a discarded solve)
  const Real dt = pmy_pack->pmesh->dt;
  if (pmy_pack->phydro != nullptr) {
    if (pmy_pack->phydro->use_dfl) {pmy_pack->phydro->DflMomentum(dt);}
  } else if (pmy_pack->pmhd != nullptr && pmy_pack->pmhd->use_dfl) {
    pmy_pack->pmhd->DflMomentum(dt);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FluxConeState
//! \brief flux_cone of the stored state, after the last change of E in the stage
//! (write-back limiters and floors, merge_lat, FloorGasCap): |F| <= c E.  The momentum
//! V dF/c^2 cut is booked (FluxConeBook), its L_z (sph, cs) in the L_z ledger (LzBook):
//! the gas takes none of it.  E, the bound, does not move again

void RadiationVet::FluxConeState() {
  if (dtr_fail || t2_fail) return;   // (a discarded solve)
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  auto u0_ = u0;
  auto fx = ScratchView<DvceArray5D<Real>>("cln_fcx", nmb1 + 1, 3, nx3, nx2, nx1);
  auto lx = ScratchView<DvceArray4D<Real>>("cln_lxx", nmb1 + 1, u0.extent_int(2),
                                           u0.extent_int(3), u0.extent_int(4));
  if (cln_dbgcone == pmy_pack->pmesh->ncycle && global_variable::my_rank == 0) {
    par_for("cln_dbgcone", DevExeSpace(), 0, 0, KOKKOS_LAMBDA(const int) {
      u0_(0,VET_F3,ks,js,is) = 2.0*x.c*u0_(0,VET_E,ks,js,is);
    });
  }
  par_for("cln_fcones", DevExeSpace(), 0, nmb1, ks, id.ke, js, id.je, is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real d[3];
    const bool cut = FluxConeCut(x.c*u0_(m,VET_E,k,j,i), u0_(m,VET_F1,k,j,i),
                                 u0_(m,VET_F2,k,j,i), u0_(m,VET_F3,k,j,i), d);
    const Real a = CellVolume(x, m, k, j, i)/(x.c*x.c);
    for (int c = 0; c < 3 && cut; ++c) u0_(m,VET_F1+c,k,j,i) -= d[c];
    lx(m,k,j,i) = a*d[2]*LzArm(x, m, k, j, i);   // (frame of y: F_phi)
    ToHydroFrame(x, m, k, j, i, d, true);
    for (int c = 0; c < 3; ++c) fx(m,c,k-ks,j-js,i-is) = a*d[c];
  });
  const Real n = cln_fcn[0];
  FluxConeBook(fx, false);
  if (cln_fcn[0] == n || !cln_feedback || !cln_lzbook) return;
  LzBook(GlobalSums(pmy_pack, "cln_lzsx", 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s, Real &) {
    s += lx(m,k,j,i);
  })[0], false);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FluidRefresh
//! \brief restrict, exchange, bound and invert the fluid after a write of u0.
//! Hydro: the hydro task calls. MHD: only u0 is exchanged, through pbval_u directly
//! (MHD::InitRecv/ClearRecv(-1) would wait on B receives never sent: deadlock).
//! lat = false: skip the merged lateral groups' average.

void RadiationVet::FluidRefresh(Driver *pdrive, bool lat) {
  if (pmy_pack->pmhd != nullptr) {
    mhd::MHD *pm = pmy_pack->pmhd;
    (void) pm->RestrictU(pdrive, 0);
    (void) pm->pbval_u->InitRecv(pm->nmhd + pm->nscalars);
    (void) pm->pbval_u->PackAndSendCC(pm->u0, pm->coarse_u0);
    (void) pm->pbval_u->ClearSend();
    (void) pm->pbval_u->ClearRecv();
    (void) pm->pbval_u->RecvAndUnpackCC(pm->u0, pm->coarse_u0);
    if (pmy_pack->pmesh->play != nullptr) {   // (layered: the interface ghosts, as RecvB)
      pmy_pack->pmesh->play->FillCC(pm->u0, &pm->b0, (pm->nmhd > 4) ? IEN : -1,
                                    pm->use_etotgrav ? &pm->phicc0 : nullptr, 0, -1, true,
                                    IM1);
      if (pm->pbval_uw != nullptr) {   // (cubed sphere: the seam x interface corners)
        LayerBV::SeamCorners(pm->pbval_uw, pm->u0, pm->coarse_u0, nullptr, nullptr,
                             nullptr);
      }
    }
    (void) pm->ApplyPhysicalBCs(pdrive, 0);
    (void) pm->Prolongate(pdrive, 0);
    (void) pm->ConToPrim(pdrive, 0);
    return;
  }
  hydro::Hydro *ph = pmy_pack->phydro;
  if (ph == nullptr) return;
  // the gas the solve wrote, back to group values
  if (lat && ph->pmlat != nullptr && ph->pmlat->on) {
    ph->pmlat->Average(ph->u0, ph->nhydro, ph->nhydro + ph->nscalars, 0, ph->phicc0,
                       ph->use_etotgrav);
    eint_ledger::Mark(pmy_pack->pmesh, "mrglat");
  }
  (void) ph->RestrictU(pdrive, 0);
  (void) ph->InitRecv(pdrive, -1);    // stage < 0 suppresses InitFluxRecv
  (void) ph->SendU(pdrive, 0);
  (void) ph->ClearSend(pdrive, -1);   // stage = -1: only clear SendU
  (void) ph->ClearRecv(pdrive, -1);   // stage = -1: only clear RecvU
  (void) ph->RecvU(pdrive, 0);
  (void) ph->ApplyPhysicalBCs(pdrive, 0);
  (void) ph->Prolongate(pdrive, 0);
  (void) ph->ConToPrim(pdrive, 0);
}

}  // namespace radvet
