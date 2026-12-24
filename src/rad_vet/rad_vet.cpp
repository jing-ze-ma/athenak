//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet.cpp
//! \brief RadiationVet constructor: reads the <rad_vet> keys, checks them and allocates
//! the module's arrays.

#include <float.h>
#include <utility>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "coordinates/cubed_sphere.hpp"
#include "rad_vet/rad_vet.hpp"
#include "utils/scratch_view.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_faces.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "utils/x1_rows.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::RadiationVet
//! \brief reads <rad_vet>, checks the configuration and allocates the arrays.

RadiationVet::RadiationVet(MeshBlockPack *ppack, ParameterInput *pin) :
    u0("vet_u0",1,1,1,1,1),
    u1("vet_u1",1,1,1,1,1),
    coarse_u0("vet_coarse_u0",1,1,1,1,1),
    uflx("vet_uflx",1,1,1,1,1),
    pmy_pack(ppack) {
  c_light = pin->GetReal("rad_vet","c_light");
  if (!(c_light > 0.0)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet>/c_light must be positive" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  chat = c_light;   // no reduced speed of light
  // keys and checks, in this order (the order of the parameter dump)
  ReadSchemeKeys(pin);    // rad_vet_params.cpp
  CheckGeometry(pin);     // rad_vet_geometry.cpp
  ReadMatterKeys(pin);    // rad_vet_params_matter.cpp
  ReadClosureKeys(pin);   // rad_vet_params_closure.cpp

  // the VET face states read two cells beyond the face
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  if (indcs.ng < 2) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet> requires at least 2 ghost zones, but <mesh>/nghost="
      << indcs.ng << std::endl;
    std::exit(EXIT_FAILURE);
  }

  dtnew = (FLT_MAX);
  dt_sub = 0.0;
  nsub = 1;

  // allocate arrays
  int nmb = std::max((ppack->nmb_thispack), (ppack->pmesh->nmb_maxperrank));
  int ncells1 = indcs.nx1 + 2*(indcs.ng);
  int ncells2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
  int ncells3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
  RV_REALLOC(u0, nmb, VET_NVAR, ncells3, ncells2, ncells1);
  RV_REALLOC(u1, nmb, VET_NVAR, ncells3, ncells2, ncells1);
  // face fluxes of the explicit stage tasks (never in the implicit task list): dummies
  RV_REALLOC(uflx.x1f, nmb, VET_NVAR, 1, 1, 1);
  RV_REALLOC(uflx.x2f, nmb, VET_NVAR, 1, 1, 1);
  RV_REALLOC(uflx.x3f, nmb, VET_NVAR, 1, 1, 1);
  // rho*kappa in the ghost cells too
  RV_REALLOC(opac, nmb, VET_NOPAC, ncells3, ncells2, ncells1);
  Kokkos::deep_copy(opac, 0.0);
  // force_reference: a valid View to capture; the pgen replaces it (SetForceReference)
  if (force_ref != VET_FREF_NONE) {
    RV_REALLOC(arad_ref, nmb, ncells3, ncells2, ncells1);
    Kokkos::deep_copy(arad_ref, 0.0);
  }
  // MHD: |B|^2/2 of the field, every cell incl. ghosts
  if (fl_mhd) {
    RV_REALLOC(emag0, nmb, ncells3, ncells2, ncells1);
  } else {
    RV_REALLOC(emag0, 1, 1, 1, 1);
  }
  RV_REALLOC(cnt, VET_NCNT);
  for (int n=0; n<VET_NCNT; ++n) {cnt.h_view(n) = 0.0;}
  cnt.modify_host();
  cnt.sync_device();

  // the implicit solver's parameters, checks and arrays
  ImplicitInit(pin);
  // clean sc rays with a reflecting top: the mirror reads the last build
  cln_scmem = vgd_on && sph_geom && ibc_x1max == VET_IBC_REFLECT;
  // ray_cut: the ray cut (RayCut), sc rays on 3-D sp without a reflecting top
  const Mesh *pm = ppack->pmesh;
  // (every geometry with an x1 shell order: spherical polar, the cubed sphere and the
  // Cartesian slab's x1 planes (its sweep starts at vgd_scut too; ThickFrame: the global
  // frame there))
  const bool ok = vgd_on && pm->three_d && !cln_scmem && ibc_x1max != VET_IBC_REFLECT;
  cln_rcut_on = ok;
  if (!ok && global_variable::my_rank == 0) {
    std::cout << "<rad_vet> clean_ray_cut: off (not sc rays on a 3-D mesh without a "
              << "reflecting top)" << std::endl;
  }
  if (cln_rcut_on) {
    // (a deck or an older restart file that names ray_cut_r keeps that cut)
    const Real err0 = pin->DoesParameterExist("rad_vet","ray_cut_r") ? 0.0 : 1.0e-4;
    cln_rcut_r = pin->GetOrAddReal("rad_vet","ray_cut_r",0.003);
    if (!(cln_rcut_r > 0.0 && cln_rcut_r <= 1.0)) {
      RadVetFatal("<rad_vet>/ray_cut_r must be in (0, 1]");
    }
    // the time-dependent ray arrays' margin below the cut
    cln_rcut_pad = std::max(pin->GetOrAddInteger("rad_vet","ray_cut_pad",16), 0);
    // a thick cell (chi dr >= ray_cut_thick) asks for no rays by its R (0 off; the thick
    // cell keeps the thick flux)
    cln_rcut_thick = pin->GetOrAddReal("rad_vet","ray_cut_thick",20.0);
    // ray_cut_err > 0: the cut from the rms error of the limit over a shell (RayShares)
    // in place of the largest R of its cells, for every kind of rays
    cln_rcut_err = pin->GetOrAddReal("rad_vet","ray_cut_err",err0);
    if (!(cln_rcut_err >= 0.0 && cln_rcut_err < 0.2)) {
      RadVetFatal("<rad_vet>/ray_cut_err must be in [0, 0.2)");
    }
    // the cut in a restart file (RayCut)
    cln_rcut = pin->GetOrAddInteger("rad_vet","ray_cut_now",-1);
    // the TD rays' base (HrTdLatePrep, HrTdBase)
    vgd_tdb0_rst = pin->GetOrAddInteger("rad_vet","ray_td_base",-1);
    // the bound the file's run had (ScHeadCut; written only with mesh/x1_head_*)
    if (pm->X1HeadCells() > 0 && pin->DoesParameterExist("rad_vet","ray_cut_floor")) {
      cln_rcut_lo_rst = pin->GetInteger("rad_vet","ray_cut_floor");
    }
    pin_rcut_ = pin;
  }
  if (sph_geom) {SphericalCheck(pin);}
  if (cs_geom) {
    CubedInit();
  }

  // boundary buffers
  pbval_u = new MeshBoundaryValuesCC(ppack, pin, false);
  // <mesh>/cs_seam_blockend = extend also on E, F (bvals_cc.cpp's along-seam resample)
  pbval_u->cs_blockend_ext_ = CsSeamBlockendExtend(ppack, pin);
  pbval_u->InitializeBuffers(VET_NVAR);
  // (F2, F3) is the tangential pair; E and F1 (radial) are scalars. Cubed sphere: F is
  // in the frame of y (r_hat, theta_hat, phi_hat), the same at both sides of a seam
  pbval_u->SetVectorPairs(VET_NVAR, ppack->pmesh->use_cubed_sphere ?
                          std::vector<std::pair<int,int>>{} :
                          std::vector<std::pair<int,int>>{{VET_F2, VET_F3} });

  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet>: c=" << c_light
              << " closure=" << ((vet_sc || vgd_on) ? "sc" : "analytic")
              << std::endl;
    std::cout << "         kappa_p=" << kappa_p << " kappa_e=" << kappa_e
              << " kappa_f=" << kappa_f << " kappa_s=" << kappa_s
              << " coupling=" << (coupling ? "true" : "false")
              << " gas_feedback=" << (gas_feedback ? "true" : "false")
              << " arad=" << arad << std::endl;
    std::cout << "         opacity=" << (opacity_type == VET_OPAC_TABLE ? "table" : "")
              << " force_reference="
              << (force_ref == VET_FREF_WB_ARAD ? "wb_arad" :
                  (force_ref == VET_FREF_CLEAN ? "clean" : "none"))
              << " temp_unit_kelvin=" << otab.tunit
              << " rho_unit_cgs=" << otab.dunit << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::~RadiationVet
//! \brief waits for pending table work, frees IPC buffers, prints the reports

RadiationVet::~RadiationVet() {
  if (marena_bound) {ScratchHook() = nullptr;}   // ScratchCarve's provider
  delete vgd_ov;
  delete vgd_pl;
  for (auto *t : vgd_ovc) {delete t;}
#if defined(KOKKOS_ENABLE_CUDA)
  if (vgd_ipc_state == 1) {     // vet_gd_halo_ipc
    (void)cudaDeviceSynchronize();
    for (void *q : vgd_ipc_open) {
      if (q != nullptr) {(void)cudaIpcCloseMemHandle(q);}
    }
    (void)cudaFree(vgd_ipc_rbuf);
    (void)cudaFree(vgd_ipc_sig);
    (void)cudaFree(vgd_ipc_err);
  }
#endif
#if defined(KOKKOS_ENABLE_HIP)
  if (vgd_ipc_state == 1) {     // vet_gd_halo_ipc (HIP)
    (void)hipDeviceSynchronize();
    for (void *q : vgd_ipc_open) {
      if (q != nullptr) {(void)hipIpcCloseMemHandle(q);}
    }
    (void)hipFree(vgd_ipc_rbuf);
    (void)hipFree(vgd_ipc_sig);
    (void)hipFree(vgd_ipc_err);
  }
#endif
  if (vgd_on) {vgd_oos_all = ScOosAll();}   // (every rank: a sum)
  if (cln_poisonon && global_variable::my_rank == 0) {
    std::cout << "<rad_vet> dbg_poison (rank 0): ghost slots left poisoned after the "
              << "exchanges (summed over fills) " << cln_poisoncnt << std::endl;
  }
  VetRayReport();
  ReportCounters();
  ImplicitReport();
  Time2Report();      // time_scheme = sdirk2
  if (vet_sc) {ScCartReport();}
  delete pbval_u;
  if (pbval_vs != nullptr) {delete pbval_vs;}
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::SetSubsteps
//! \brief the stage dt of a mesh step: one solve per step (no sub-cycling)

int RadiationVet::SetSubsteps(Real dt_mesh) {
  nsub = 1;
  dt_sub = dt_mesh;
  return nsub;
}

}  // namespace radvet
