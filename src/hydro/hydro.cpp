//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file hydro.cpp
//! \brief implementation of Hydro class constructor and assorted other functions

#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <algorithm>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "eos/eos.hpp"
#include "diffusion/viscosity.hpp"
#include "diffusion/conduction.hpp"
#include "srcterms/srcterms.hpp"
#include "shearing_box/shearing_box.hpp"
#include "shearing_box/orbital_advection.hpp"
#include "bvals/bvals.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_am.hpp"
#include "utils/fofc_flags.hpp"
#include "utils/p_ledger.hpp"
#include "utils/recipe.hpp"
#include "hydro/hydro_mergelat.hpp"
#include "hydro/hydro_ringavg.hpp"

namespace hydro {
//----------------------------------------------------------------------------------------
// constructor, initializes data structures and parameters

Hydro::Hydro(MeshBlockPack *ppack, ParameterInput *pin) :
    pmy_pack(ppack),
    u0("cons",1,1,1,1,1),
    w0("prim",1,1,1,1,1),
    coarse_u0("ccons",1,1,1,1,1),
    coarse_w0("cprim",1,1,1,1,1),
    u1("cons1",1,1,1,1,1),
    uflx("uflx",1,1,1,1,1),
    phi0("phi_fc",1,1,1,1),
    phicc0("phi_cc",1,1,1,1),
    phicc_wb("phi_cc",1,1,1,1),
    phi_wb_x1f("phi_fc",1,1,1,1),
    u0wb("conswb",1,1,1,1,1),
    w0wb("primwb",1,1,1,1,1),
    w0facewb("primfwb",1,1,1,1,1),
    pwb("preswb",1,1,1,1),
    pfacewb("presfwb",1,1,1,1),
    utest("utest",1,1,1,1,1),
    fofc("fofc",1,1,1,1),
    fofc_cnt("fofc_cnt",1,1,1,1) {
  // Total number of MeshBlocks on this rank to be used in array dimensioning
  int nmb = std::max((ppack->nmb_thispack), (ppack->pmesh->nmb_maxperrank));

  // (1) construct EOS object (no default)
  std::string eqn_of_state = pin->GetString("hydro","eos");
  // ideal gas EOS
  if (eqn_of_state.compare("ideal") == 0) {
    if (pmy_pack->pcoord->is_special_relativistic) {
      peos = new IdealSRHydro(ppack, pin);
    } else if (pmy_pack->pcoord->is_general_relativistic) {
      peos = new IdealGRHydro(ppack, pin);
    } else {
      peos = new IdealHydro(ppack, pin);
    }
    nhydro = 5;
  // general EOS (non-relativistic only)
  } else if (eqn_of_state.compare("general") == 0) {
    if (pmy_pack->pcoord->is_special_relativistic ||
        pmy_pack->pcoord->is_general_relativistic) {
      std::cout << "### FATAL ERROR in "<< __FILE__ <<" at line " << __LINE__ << std::endl
                << "<hydro>/eos = general cannot be used with SR/GR" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    peos = new GeneralHydro(ppack, pin);
    nhydro = 5;
  // isothermal EOS
  } else if (eqn_of_state.compare("isothermal") == 0) {
    if (pmy_pack->pcoord->is_special_relativistic ||
        pmy_pack->pcoord->is_general_relativistic) {
      std::cout << "### FATAL ERROR in "<< __FILE__ <<" at line " << __LINE__ << std::endl
                << "<hydro>/eos = isothermal cannot be used with SR/GR" << std::endl;
      std::exit(EXIT_FAILURE);
    } else {
      peos = new IsothermalHydro(ppack, pin);
      nhydro = 4;
    }
  // EOS string not recognized
  } else {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<hydro>/eos = '" << eqn_of_state << "' not implemented" << std::endl;
    std::exit(EXIT_FAILURE);
  }

  // (2) Initialize scalars, diffusion, source terms
  nscalars = pin->GetOrAddInteger("hydro","nscalars",0);
  // the dt report key (hydro_newdt.cpp), read only when named
  {
    extern int dt_report_key;
    if (pin->DoesParameterExist("hydro","dt_report")) {
      dt_report_key = pin->GetInteger("hydro","dt_report");
    }
    extern Real dt_floor_courant_key;
    if (pin->DoesBlockExist("rad_vet") ||
        pin->DoesParameterExist("hydro","dt_floor_courant")) {
      // (default with floorcap_rho: 0.6)
      const bool fcap = pin->DoesParameterExist("rad_vet","floorcap_rho") &&
          pin->GetReal("rad_vet","floorcap_rho") > 0.0 &&
          recipe::Fix(pin, "hydro", "dt_floor_courant", "0.6", "0");
      dt_floor_courant_key = pin->GetOrAddReal("hydro","dt_floor_courant",
                                               fcap ? 0.6 : 0.0);
    }
  }
  // P4: the passive-tracer layout shared with MHD (mhd/mhd_tracers.hpp): the
  // floor-mass tracer <hydro>/floor_tracer (read only when named; default off) is the
  // LAST scalar slot. Off, nscalars and every path are unchanged. Hydro has no x_e
  // tracer (its consumer, the resistivity, is MHD only).
  if (mhd::NamedTrue(pin, "hydro", "xe_tracer")) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "<hydro>/xe_tracer is not implemented (MHD only: its "
              << "consumer is the resistivity); use <mhd>/xe_tracer" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  tracers = mhd::ReadTracerLayout(pin, "hydro");
  tracers.nuser = nscalars;
  nscalars = tracers.Total();
  floor_tracer = tracers.fl;
  ifltr = tracers.fl ? (nhydro + tracers.FlOff()) : -1;
  // (hydro/dual_energy.hpp): every key read only when named
  dual.Read(pin, "hydro", peos->eos_data, nhydro, tracers.DuOff());
  if (floor_tracer) {
    if (nhydro != 5 || pmy_pack->pcoord->is_special_relativistic ||
        pmy_pack->pcoord->is_general_relativistic) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<hydro>/floor_tracer needs a non-relativistic hydro "
                << "with an energy equation (eos ideal or general)" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    peos->eos_data.ifltr = ifltr;
    if (pin->DoesParameterExist("hydro","floor_tracer_margin")) {
      fltr_margin = pin->GetReal("hydro","floor_tracer_margin");
    }
    if (pin->DoesParameterExist("hydro","floor_tracer_fmax")) {
      fltr_fmax = pin->GetReal("hydro","floor_tracer_fmax");
    }
    if (fltr_margin < 1.0 || fltr_fmax <= 0.0 || fltr_fmax > 1.0) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<hydro>/floor_tracer needs floor_tracer_margin >= 1 and "
                << "0 < floor_tracer_fmax <= 1" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (global_variable::my_rank == 0) {
      std::cout << "<hydro>/floor_tracer: floor-added mass in scalar slot " << ifltr
                << " (nscalars " << nscalars << "); drained once per cycle where rho > "
                << fltr_margin << " x dfloor, at most " << fltr_fmax
                << " of the cell mass per cycle" << std::endl;
    }
  }

  // Viscosity (if requested in input file)
  if (pin->DoesParameterExist("hydro","isotropic_viscosity")) {
    pvisc = new Viscosity("hydro", ppack, pin);
  } else {
    pvisc = nullptr;
  }

  // Thermal conduction (if requested in input file)
  // isotropic_conduction = none: no conduction module at all, exactly as if the key
  // were absent (lets a restart drop it: ck-nq2, the ck two-stream down to the wall)
  if (pin->DoesParameterExist("hydro","isotropic_conduction") &&
      pin->GetString("hydro","isotropic_conduction").compare("none") != 0) {
    if (peos->eos_data.is_ideal) {
      pcond = new Conduction("hydro", ppack, pin);
    } else {
      std::cout << "### FATAL ERROR in "<< __FILE__ <<" at line " << __LINE__ << std::endl
                << "Thermal conduction in hydro requires ideal gas EOS" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  } else {
    pcond = nullptr;
  }

  // Source terms (if needed)
  if (pin->DoesBlockExist("hydro_srcterms")) {
    psrc = new SourceTerms("hydro_srcterms", ppack, pin);
  }

  // (3) read time-evolution option [already error checked in driver constructor]
  // Then initialize memory and algorithms for reconstruction and Riemann solvers
  std::string evolution_t = pin->GetString("time","evolution");

  // allocate memory for conserved and primitive variables
  // With AMR, maximum size of Views are limited by total device memory through an input
  // parameter, which in turn limits max number of MBs that can be created.
  {
    auto &indcs = pmy_pack->pmesh->mb_indcs;
    int ncells1 = indcs.nx1 + 2*(indcs.ng);
    int ncells2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
    int ncells3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
    Kokkos::realloc(u0, nmb, (nhydro+nscalars), ncells3, ncells2, ncells1);
    Kokkos::realloc(w0, nmb, (nhydro+nscalars), ncells3, ncells2, ncells1);
    // derived thermodynamic variables are only needed for an expensive (general) EOS
    if (peos->eos_data.IsGeneral()) {
      Kokkos::realloc(wder, nmb, NDERIVED, ncells3, ncells2, ncells1);
      Kokkos::realloc(wtemp, nmb, ncells3, ncells2, ncells1);
    }
    // <hydro>/dfloor_keep_velocity with deferred conserved floors (the cubed sphere):
    // the metric-correct kinetic-energy correction is made by GnomonicEquiangleRaiseVel,
    // which reads fv from here. Needed for both EOS flavours, so it sits outside the
    // general-EOS branch above.
    if (peos->eos_data.dfloor_keep_velocity && peos->eos_data.defer_cons_floors) {
      Kokkos::realloc(dfl_fv, nmb, ncells3, ncells2, ncells1);
      Kokkos::deep_copy(dfl_fv, 1.0);
    }
  }

  // allocate memory for conserved variables on coarse mesh
  if (ppack->pmesh->multilevel) {
    auto &indcs = pmy_pack->pmesh->mb_indcs;
    int n_ccells1 = indcs.cnx1 + 2*(indcs.ng);
    int n_ccells2 = (indcs.cnx2 > 1)? (indcs.cnx2 + 2*(indcs.ng)) : 1;
    int n_ccells3 = (indcs.cnx3 > 1)? (indcs.cnx3 + 2*(indcs.ng)) : 1;
    Kokkos::realloc(coarse_u0, nmb, (nhydro+nscalars), n_ccells3, n_ccells2, n_ccells1);
    Kokkos::realloc(coarse_w0, nmb, (nhydro+nscalars), n_ccells3, n_ccells2, n_ccells1);
  }

  // allocate boundary buffers for conserved (cell-centered) variables
  pbval_u = new MeshBoundaryValuesCC(ppack, pin, false);
  pbval_u->cs_rho_guard = ppack->pmesh->cs_seam_rho_guard;
  pbval_u->cs_lin_resample = ppack->pmesh->cs_seam_resample_linear;
  pbval_u->cs_blockend_ext_ = CsSeamBlockendExtend(ppack, pin);
  pbval_u->InitializeBuffers((nhydro+nscalars));
  // shared seam flux: the seam face-state exchange (hydro.hpp); cubed sphere, and the
  // theta-periodic wrap of a spherical-polar mesh (x2 faces only)
  const bool spw = ppack->pmesh->sp_wrap_x2;
  if ((ppack->pmesh->use_cubed_sphere && ppack->pmesh->cs_seam_flux == 3) || spw) {
    cs_seam_shared = true;
    const int nfs = nhydro + nscalars + NDERIVED;
    pbval_fs = new MeshBoundaryValuesCC(ppack, pin, false);
    pbval_fs->seam_raw = true;
    pbval_fs->seam_wrap = spw;
    pbval_fs->InitializeBuffers(nfs);
    auto &ind = ppack->pmesh->mb_indcs;
    const int n1 = ind.nx1 + 2*ind.ng, n2 = ind.nx2 + 2*ind.ng, n3 = ind.nx3 + 2*ind.ng;
    pseamfs = new DvceFaceFld5D<Real>("cs_seamfs", nmb, nfs, n3, n2, n1);
    Kokkos::realloc(pseamfs->x1f, nmb, nfs, 1, 1, 1);   // x1 faces never cross a seam
    if (spw) Kokkos::realloc(pseamfs->x3f, nmb, nfs, 1, 1, 1);   // (nor x3 on the wrap)
  }

  // Orbital advection and shearing box BCs (if requested in input file)
  if (pin->DoesBlockExist("shearing_box")) {
    porb_u = new OrbitalAdvectionCC(ppack, pin, (nhydro+nscalars));
    psbox_u = new ShearingBoxCC(ppack, pin, (nhydro+nscalars));
  } else {
    porb_u = nullptr;
    psbox_u = nullptr;
  }

  // determine if etotgrav and local well-balanced scheme is enabled
  // default true where supported (hydro::etotgrav_pgen_default, an energy
  // equation, no refinement) under the new default set (utils/recipe.hpp)
  if (!pin->DoesParameterExist("hydro","etotgrav") && etotgrav_pgen_default &&
      pin->GetString("hydro","eos") != "isothermal" &&
      !pmy_pack->pmesh->multilevel) {
    if (recipe::NewDefaults(pin)) {
      pin->GetOrAddBoolean("hydro","etotgrav",true);
      recipe::Log("<hydro>/etotgrav = true (default where supported)");
    } else {
      recipe::Log("<hydro>/etotgrav = false (" + std::string(
          "restart input has no key") + ": the old default)");
    }
  }
  // (read only when named): see hydro.hpp top_ghost_prim_copy
  if (pin->DoesParameterExist("hydro","top_ghost_prim_copy")) {
    top_ghost_prim_copy = pin->GetBoolean("hydro","top_ghost_prim_copy");
  }
  use_etotgrav = pin->GetOrAddBoolean("hydro","etotgrav",false);
  // the energy-only ghost refresh after the operator-split source (default
  // ON after the bitwise gates; <hydro>/split_bval_fast = false restores the full
  // refresh; read only when named; see Hydro::SplitBvalFastOK). Not with refinement,
  // shearing box / orbital advection or the polar grid: their halos are not plain copies
  // or seam resamples, which is all the check below covers.
  sbf_on = pin->DoesParameterExist("hydro","split_bval_fast") ?
           pin->GetBoolean("hydro","split_bval_fast") : true;
  // Default split_c2p_once = true on a fresh start and on a restart whose input lacks the
  // key (the value is recorded); an explicit key wins.
  if (!pin->DoesParameterExist("hydro","split_c2p_once")) {
    pin->GetOrAddBoolean("hydro","split_c2p_once",true);
    recipe::Log("<hydro>/split_c2p_once = true (default, fresh start and restart)");
  }
  scp_once = pin->DoesParameterExist("hydro","split_c2p_once") ?
             pin->GetBoolean("hydro","split_c2p_once") : false;
  if (sbf_on && (pmy_pack->pmesh->multilevel ||
                 pin->DoesBlockExist("shearing_box") ||
                 pin->DoesBlockExist("orbital_advection"))) {
    sbf_on = false;
  }
  // SMR/AMR is not supported with etotgrav: the coarse-buffer inversion used for
  // primitive prolongation (bvals/prolong_prims.cpp) reads e + rho*Phi as the internal
  // energy, the conserved prolongation of rho*Phi is removed again with the FINE
  // potential, and a regrid never rebuilds phicc0/phi0 on the new blocks.
  if (use_etotgrav && pmy_pack->pmesh->multilevel) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "<hydro>/etotgrav = true is not supported with mesh "
              << "refinement (SMR/AMR): the potential energy is not handled at level "
              << "boundaries or on regrid." << std::endl;
    std::exit(EXIT_FAILURE);
  }
  use_wellbalance_dynamic = pin->GetOrAddBoolean("hydro","wellbalance_dynamic",false);
  use_wb_x1 = pin->GetOrAddBoolean("hydro","wb_x1",false);
  // Ideal-gas x1 WB cache (BuildWBCache) safety keys:
  // <hydro>/wb_clamp_ideal: polytropic closed form limits the T DECREASE over a
  // segment to t0/2, as the general-EOS walk does (getWBerho, clamp_dt);
  // <hydro>/wb_guard_ideal: WBGuard flattens a non-finite, non-positive or absurd
  // walked stencil to its anchor (backstop).
  // Both DEFAULT true on a fresh run where that path is active (wb_x1 with a
  // non-general EOS); a restart whose input lacks a key keeps the old default (off,
  // one line); an explicit value always wins.
  const bool wbi_path = use_wb_x1 && !peos->eos_data.IsGeneral();
  auto wbi_default = [&](const char *key) {
    if (!wbi_path || pin->DoesParameterExist("hydro", key)) return false;
    if (!global_variable::restart_run) return true;
    if (global_variable::my_rank == 0) {
      std::cout << "hydro: restart input has no hydro/" << key << ": keeping the old "
                << "default (off); set it true to switch" << std::endl;
    }
    return false;
  };
  wb_guard_ideal = pin->GetOrAddBoolean("hydro","wb_guard_ideal",
                                        wbi_default("wb_guard_ideal"));
  wb_clamp_ideal = pin->GetOrAddBoolean("hydro","wb_clamp_ideal",
                                        wbi_default("wb_clamp_ideal"));
  use_wb_rho = pin->GetOrAddBoolean("hydro","wb_rho",false);
  // <hydro>/wall_wb_onesided (hydro.hpp, reconstruct/wb_wall.hpp): default true whenever
  // the x1 dynamic WB scheme is on and the key is not named, on a fresh start and on a
  // restart (recorded); it acts only at closed / reflecting x1 walls.  An explicit key
  // always wins.
  if (!pin->DoesParameterExist("hydro","wall_wb_onesided") &&
      use_wellbalance_dynamic && use_wb_x1) {
    pin->GetOrAddBoolean("hydro","wall_wb_onesided",true);
    recipe::Log("<hydro>/wall_wb_onesided = true (default with wellbalance_dynamic + "
                "wb_x1, fresh start and restart; acts at closed / reflecting x1 walls)");
  }
  if (pin->DoesParameterExist("hydro","wall_wb_onesided")) {
    wall_wb_onesided = pin->GetBoolean("hydro","wall_wb_onesided");
  }
  // switch the x1 well-balanced reconstruction off above this radius (0 = never); see
  // the declaration in hydro.hpp. Only the position-aware x1 path (spherical polar and
  // cubed sphere, where x1v is the radius) honours it -- a Cartesian mesh has no radius
  // to compare against.
  wb_rmax = pin->GetOrAddReal("hydro","wb_rmax",0.0);
  nan_report = pin->GetOrAddBoolean("problem","nan_report",false);
  // am_transport defaults on (cs, multi-D sp, fresh dynamic runs): AmModule
  {
    // (DefaultOn first: it is false at once when am_transport itself is named)
    const bool amd = hydro::AmModule::DefaultOn(ppack, pin, "hydro");
    if (amd || hydro::AmModule::Named(pin, "hydro")) {
      pam = new hydro::AmModule(ppack, pin, "hydro");
      pam->am_default = amd;
    }
  }
  if (hydro::MergeLat::Named(pin)) {
    pmlat = new hydro::MergeLat(ppack, pin);
  }
  // <hydro>/merge_lat_blockend = flat (the old rule: a 'narrow' merged
  // group at EVERY MeshBlock edge takes a zero slope, so the result depends on the
  // MeshBlock layout) | exchange (internal block faces exchange the one cell the group
  // PLM needs; layout-independent). Default exchange (recorded), also on a restart
  // without the key
  if (pmlat != nullptr && pmlat->on) {
    const bool ex = (global_variable::restart_run || recipe::NewDefaults(pin)) &&
                    recipe::Fix(pin, "hydro", "merge_lat_blockend", "exchange", "flat");
    const std::string mb = pin->GetOrAddString("hydro", "merge_lat_blockend",
                                               ex ? "exchange" : "flat");
    recipe::OldStored(pin, "hydro", "merge_lat_blockend", "flat", "exchange");
    if (mb == "exchange") {
      mlat_exch = true;
    } else if (mb != "flat") {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl
                << "<hydro>/merge_lat_blockend = flat | exchange" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    auto &ind = ppack->pmesh->mb_indcs;
    if (mlat_exch && (ind.nx2 < 2*pmlat->fbig || ind.nx3 < 2*pmlat->fbig)) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<hydro>/merge_lat_blockend = exchange needs MeshBlock "
                << "nx2, nx3 >= 2 x the largest merge_lat_f (" << pmlat->fbig
                << "), else name merge_lat_blockend=flat"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (mlat_exch) {
      const int nfs = nhydro + nscalars + NDERIVED;
      pbval_ml = new MeshBoundaryValuesCC(ppack, pin, false);
      pbval_ml->seam_raw = true;
      pbval_ml->seam_same_panel = true;
      pbval_ml->InitializeBuffers(nfs);
      if (pseamfs != nullptr && ppack->pmesh->use_cubed_sphere) {
        // cubed-sphere seam faces and internal faces never coincide: one record (the sp
        // wrap faces are internal periodic faces too: a record of their own)
        pmlfs = pseamfs;
      } else {
        const int n1 = ind.nx1 + 2*ind.ng, n2 = ind.nx2 + 2*ind.ng;
        const int n3 = ind.nx3 + 2*ind.ng;
        pmlfs = new DvceFaceFld5D<Real>("mlat_blockend", nmb, nfs, n3, n2, n1);
        Kokkos::realloc(pmlfs->x1f, nmb, nfs, 1, 1, 1);
        mlat_own_rec = true;
      }
      // internal-face mask from the (static) neighbour table: same panel, same level,
      // not polar; buffers 8 / 12 = x2 inner / outer face, 24 / 28 = x3
      auto &nghbr = ppack->pmb->nghbr;
      auto &mbpanel = ppack->pmb->mb_panel;
      auto &mblev = ppack->pmb->mb_lev;
      Kokkos::realloc(mlat_imask, nmb);
      auto hm = Kokkos::create_mirror_view(mlat_imask);
      const int nb_[4] = {8, 12, 24, 28};
      for (int m = 0; m < nmb; ++m) hm(m) = 0;
      for (int m = 0; m < ppack->nmb_thispack; ++m) {
        int msk = 0;
        for (int q = 0; q < 4; ++q) {
          const auto nb = nghbr.h_view(m, nb_[q]);
          if (nb.gid >= 0 && nb.panel == mbpanel.h_view(m) && nb.lev == mblev.h_view(m) &&
              nb.polar <= 0) {
            msk |= (1 << q);
          }
        }
        hm(m) = msk;
      }
      Kokkos::deep_copy(mlat_imask, hm);
    }
  }
  if (pin->GetOrAddBoolean("mesh", "polar_ring_avg", false)) {
    if (pmlat != nullptr && pmlat->on) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<mesh>/polar_ring_avg and <hydro>/merge_lat_rc cannot "
                << "be combined" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    pravg = new hydro::RingAvg(ppack, pin);
  }
  // radiation-modified CFL signal speed (hydro_newdt.cpp). DEFAULT: on with an
  // IMPLICIT VET transport (<rad_vet>/transport = implicit | implicit_x1, any closure),
  // whose time step has no light-speed limit; off without <rad_vet> and with the explicit
  // transport (dt already set by the light speed). Read only when named, so the
  // parameter dump of a run without the key is unchanged.
  if (pin->DoesBlockExist("rad_vet") &&
      pin->DoesParameterExist("rad_vet","transport")) {
    std::string tr = pin->GetString("rad_vet","transport");
    rad_signal_speed = (tr.compare("implicit") == 0 || tr.compare("implicit_x1") == 0);
  }
  // (recorded in a run with <rad_vet>)
  auto rec = [&](const char *k, bool &v) {
    if (pin->DoesBlockExist("rad_vet") || pin->DoesParameterExist("hydro", k)) {
      v = pin->GetOrAddBoolean("hydro", k, v);
    }
  };
  rec("rad_signal_speed", rad_signal_speed);
  if (pin->DoesParameterExist("hydro","rad_signal_speed_inertia")) {
    rss_inertia = pin->GetBoolean("hydro","rad_signal_speed_inertia");
  }
  // (defaults with rad_signal_speed and <rad_vet>)
  rss_diff = rad_signal_speed && pin->DoesBlockExist("rad_vet") &&
             recipe::Fix(pin, "hydro", "rad_signal_speed_diff", "true", "false");
  rec("rad_signal_speed_diff", rss_diff);
  rss_phase = rss_diff &&
              recipe::Fix(pin, "hydro", "rad_signal_speed_phase", "true", "false");
  rec("rad_signal_speed_phase", rss_phase);
  if (rss_phase && !(rad_signal_speed && rss_diff)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "<hydro>/rad_signal_speed_phase = true needs "
              << "rad_signal_speed = true and rad_signal_speed_diff = true"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // allocate array of flags used with etotgrav
  if (use_etotgrav || use_wellbalance_dynamic) {
    auto &indcs = pmy_pack->pmesh->mb_indcs;
    int ncells1 = indcs.nx1 + 2*(indcs.ng);
    int ncells2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
    int ncells3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
    Kokkos::realloc(phicc0, nmb, ncells3, ncells2, ncells1);
    Kokkos::realloc(phi0.x1f, nmb, ncells3, ncells2, ncells1+1);
    Kokkos::realloc(phi0.x2f, nmb, ncells3, ncells2+1, ncells1);
    Kokkos::realloc(phi0.x3f, nmb, ncells3+1, ncells2, ncells1);
    if (use_wellbalance_dynamic) {
      // 5 stencil states x 3 channels (d, e, p) of the local hydrostatic background
      Kokkos::realloc(wbq0, nmb, 15, ncells3, ncells2, ncells1);
      Kokkos::realloc(wbg_cnt, 2);
    }
  }
  // the x1 well-balanced scheme sees the TRUE potential unless a problem generator calls
  // EnableWBEffectivePotential: these are shallow copies, the very same allocations
  if (!use_phi_wb) {
    phicc_wb = phicc0;
    phi_wb_x1f = phi0.x1f;
  }
  if (use_wellbalance_dynamic) {
    // select well-balanced scheme assumption (no default). Test for compatibility of
    // options
    std::string wb_opt = pin->GetString("hydro","wb_option");
    if (wb_opt.compare("isothermal") == 0) {
      wb_option = WBOption::isothermal;
    } else if (wb_opt.compare("isodensity") == 0) {
      wb_option = WBOption::isodensity;
    } else if (wb_opt.compare("isentropic") == 0) {
      wb_option = WBOption::isentropic;
    } else if (wb_opt.compare("adaptive") == 0) {
      wb_option = WBOption::adaptive;
    } else if (wb_opt.compare("polytropic") == 0) {
      wb_option = WBOption::polytropic;
    } else if (wb_opt.compare("isentropic_dt") == 0) {
      wb_option = WBOption::isentropic_dt;
    } else if (wb_opt.compare("adaptive_fast") == 0) {
      wb_option = WBOption::adaptive_fast;
    // Error for anything else
    } else {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<hydro> wb_option = '" << wb_opt
                << "' not implemented for hydro" << std::endl;
      std::exit(EXIT_FAILURE);
    }
      // <hydro>/wb_dirs = x1 (default) | all (read only when named)
      if (pin->DoesParameterExist("hydro","wb_dirs")) {
        const std::string wd = pin->GetString("hydro","wb_dirs");
        if (wd.compare("all") == 0) {
          wb_all = true;
        } else if (wd.compare("x1") != 0) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "<hydro>/wb_dirs must be x1 or all" << std::endl;
          std::exit(EXIT_FAILURE);
        }
      }
      if (wb_all) {
        std::string bad = "";
        if (!use_wb_x1) bad = "<hydro>/wb_x1 = true";
        if (pmy_pack->pcoord->is_general_relativistic ||
            pmy_pack->pcoord->is_special_relativistic) {
          bad = "a Newtonian mesh";
        }
        if (pmy_pack->pmesh->one_d) bad = "a 2-D or 3-D mesh";
        if (!bad.empty()) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "<hydro>/wb_dirs = all needs " << bad << std::endl;
          std::exit(EXIT_FAILURE);
        }
        wb_weight = pin->GetOrAddBoolean("hydro","wb_weight",true);
        wbw_r0 = pin->GetOrAddReal("hydro","wb_w_r0",0.1);
        wbw_r1 = pin->GetOrAddReal("hydro","wb_w_r1",0.3);
        wbw_m0 = pin->GetOrAddReal("hydro","wb_w_m0",0.2);
        wbw_m1 = pin->GetOrAddReal("hydro","wb_w_m1",0.5);
        wbw_eta = pin->GetOrAddReal("hydro","wb_w_eta",1.0e-4);
        auto &ic = pmy_pack->pmesh->mb_indcs;
        const int c1 = ic.nx1 + 2*ic.ng;
        const int c2 = (ic.nx2 > 1) ? (ic.nx2 + 2*ic.ng) : 1;
        const int c3 = (ic.nx3 > 1) ? (ic.nx3 + 2*ic.ng) : 1;
        Kokkos::realloc(wbq2, nmb, 15, c3, c2, c1);
        if (wbg_cnt.extent(0) == 0) Kokkos::realloc(wbg_cnt, 2);
        if (c3 > 1) Kokkos::realloc(wbq3, nmb, 15, c3, c2, c1);
        Kokkos::realloc(wbw, nmb, 7, c3, c2, c1);
        Kokkos::deep_copy(wbw, 1.0);
        if (global_variable::my_rank == 0) {
          std::cout << "hydro: wb_dirs = all (x2/x3 dynamic well balance), wb_weight = "
                    << (wb_weight ? "true" : "false") << std::endl;
        }
      }
      // the dynamic scheme is built on the x1 background (wb_dirs = all adds x2/x3)
      if (!use_wb_x1) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "<hydro>/wellbalance_dynamic needs wb_x1 = true"
                  << std::endl;
        std::exit(EXIT_FAILURE);
      }
  }

  // the x1 dynamic well-balance keys act only with that scheme (wb_*_ideal: ideal EOS)
  if (!use_wellbalance_dynamic ? (use_wb_x1 || use_wb_rho || wall_wb_onesided) :
      ((wb_guard_ideal || wb_clamp_ideal) && !wbi_path)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<hydro>/wb_x1, wb_rho, wall_wb_onesided act only with "
      << "wellbalance_dynamic = true, wb_guard_ideal and wb_clamp_ideal only with it "
      << "and an ideal EOS: set them false here" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // determine if static wellbalance is enabled
  use_wellbalance_static = pin->GetOrAddBoolean("hydro","wellbalance_static",false);
  use_wellbalance_static_reconst_perturb =
      pin->GetOrAddBoolean("hydro","wellbalance_static_reconst",false);
  // the deviation reconstruction reads the background arrays, which only
  // wellbalance_static allocates -- the pair is one scheme, not two options
  if (use_wellbalance_static_reconst_perturb && !use_wellbalance_static) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "<hydro>/wellbalance_static_reconst needs "
              << "<hydro>/wellbalance_static = true" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // allocate array of flags used with wellbalance
  if (use_wellbalance_static) {
    auto &indcs = pmy_pack->pmesh->mb_indcs;
    int ncells1 = indcs.nx1 + 2*(indcs.ng);
    int ncells2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
    int ncells3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
    Kokkos::realloc(u0wb, nmb, nhydro, ncells3, ncells2, ncells1);
    Kokkos::realloc(w0wb, nmb, nhydro, ncells3, ncells2, ncells1);
    Kokkos::realloc(w0facewb.x1f, nmb, nhydro, ncells3, ncells2, ncells1+1);
    Kokkos::realloc(w0facewb.x2f, nmb, nhydro, ncells3, ncells2+1, ncells1);
    Kokkos::realloc(w0facewb.x3f, nmb, nhydro, ncells3+1, ncells2, ncells1);
    // background pressure: one scalar per cell and per face, filled once (see
    // SetWbBackgroundPressure) instead of being re-derived from the background every
    // stage
    Kokkos::realloc(pwb, nmb, ncells3, ncells2, ncells1);
    Kokkos::realloc(pfacewb.x1f, nmb, ncells3, ncells2, ncells1+1);
    Kokkos::realloc(pfacewb.x2f, nmb, ncells3, ncells2+1, ncells1);
    Kokkos::realloc(pfacewb.x3f, nmb, ncells3+1, ncells2, ncells1);
  }

  // for time-evolving problems, continue to construct methods, allocate arrays
  if (evolution_t.compare("stationary") != 0) {
    // determine if FOFC is enabled
    // default true with <rad_vet>; false without, but for the problem generators that set
    // fofc_pgen_default (hydro.hpp; not on a restart whose file lacks the key)
    const bool rad_fofc = pin->DoesBlockExist("rad_vet") &&
                          pmy_pack->pmesh->mb_indcs.ng >= 3 && !pmy_pack->pmesh->multilevel;
    bool fofc_dflt = rad_fofc && recipe::Fix(pin, "hydro", "fofc", "true", "false");
    if (!rad_fofc && fofc_pgen_default && !pin->DoesParameterExist("hydro","fofc")) {
      if (global_variable::restart_run) {
        if (global_variable::my_rank == 0) {
          std::cout << "hydro: restart input has no hydro/fofc: keeping the old default "
                    << "(off); set it true to switch" << std::endl;
        }
      } else {
        fofc_dflt = true;
      }
    }
    use_fofc = pin->GetOrAddBoolean("hydro","fofc",fofc_dflt);
    if (use_fofc) {fofc_rep.Init(pin, "hydro");}
    if (use_fofc) {pbval_fofc = fofc_flags::Init(ppack, pin, "hydro");}
    // (default with <rad_vet>: adiabatic hydro on a uniform mesh)
    use_dfl = pin->DoesBlockExist("rad_vet") && nhydro == 5 &&
              !pmy_pack->pmesh->multilevel &&
              recipe::Fix(pin, "hydro", "dfloor_flux_limit", "true", "false");
    rec("dfloor_flux_limit", use_dfl);
    // <hydro>/dfloor_flux_pass (default true): the momentum DflMomentum takes leaves by a
    // face floor flux (false: it vanishes, the old sink; p_ledger flr)
    if (use_dfl) dfl_pass = pin->GetOrAddBoolean("hydro", "dfloor_flux_pass", true);
    // <hydro>/vceil_phi (default true where it applies): VphiCap, dfloor_flux.cpp
    const auto &ed = peos->eos_data;
    use_vcap = pin->DoesBlockExist("rad_vet") && ed.ekin_heat && ed.ekin_keep_x3 &&
               ed.vceil > 0.0 &&
               pmy_pack->pmesh->three_d && !pmy_pack->pmesh->multilevel &&
               pin->GetOrAddBoolean("hydro", "vceil_phi", true);
    // <hydro>/p_ledger (read only when named): the momentum ledger, utils/p_ledger.hpp
    if (pin->DoesParameterExist("hydro", "p_ledger")) {
      p_ledger::on = pin->GetBoolean("hydro", "p_ledger");
      if (p_ledger::on || pin->DoesParameterExist("hydro", "p_ledger_k1")) {
        p_ledger::Init(pin);
      }
    }
    // <hydro>/p_ledger_lz (read only when named): with it the L_z classes (p_ledger.hpp)
    if (pin->DoesParameterExist("hydro", "p_ledger_lz")) {
      p_ledger::lz = pin->GetBoolean("hydro", "p_ledger_lz");
      if (p_ledger::lz && !(pmy_pack->pmesh->use_spherical_polar &&
                            pmy_pack->pmesh->three_d && pin->DoesBlockExist("rad_vet"))) {
        std::cout << "### FATAL ERROR: <hydro>/p_ledger_lz needs a 3-D spherical-polar "
                  << "mesh and <rad_vet>" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      if (p_ledger::lz && !p_ledger::on) p_ledger::Init(pin);
      p_ledger::on = p_ledger::on || p_ledger::lz;
    }
    if (use_dfl) {
      pbval_dfl = new MeshBoundaryValuesCC(ppack, pin, false);
      pbval_dfl->SetVectorPairs(1, {});   // (the factor is a scalar)
      if (ppack->pmesh->use_cubed_sphere) {   // the seam record (hydro_fofc.cpp)
        pbval_dfs = new MeshBoundaryValuesCC(ppack, pin, false);
        pbval_dfs->seam_raw = true;
      }
    }

    // select reconstruction method (default PLM)
    std::string xorder = pin->GetOrAddString("hydro","reconstruct","plm");
    if ((pmy_pack->pmesh->use_spherical_polar || wb_all) &&
        xorder.compare("plm") != 0) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "<hydro>/reconstruct = '" << xorder << "' is not used on a "
        << "spherical-polar mesh or with wb_dirs = all: every sweep takes the grid PLM "
        << "or the well-balanced PLM there (hydro_fluxes.cpp). "
        << "Accepted: plm (or drop the line)" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (xorder.compare("dc") == 0) {
      recon_method = ReconstructionMethod::dc;
    } else if (xorder.compare("plm") == 0) {
      recon_method = ReconstructionMethod::plm;
      // check that nghost > 2 with PLM+FOFC
      auto &indcs = pmy_pack->pmesh->mb_indcs;
      if (use_fofc && indcs.ng < 3) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "FOFC and " << xorder << " reconstruction requires at "
          << "least 3 ghost zones, but <mesh>/nghost=" << indcs.ng << std::endl;
        std::exit(EXIT_FAILURE);
      }
    } else if (xorder.compare("ppm4") == 0 ||
               xorder.compare("ppmx") == 0 ||
               xorder.compare("wenoz") == 0) {
      // check that nghost > 2
      auto &indcs = pmy_pack->pmesh->mb_indcs;
      if (indcs.ng < 3) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << xorder << " reconstruction requires at least 3 ghost zones, "
          << "but <mesh>/nghost=" << indcs.ng << std::endl;
        std::exit(EXIT_FAILURE);
      }
      // check that nghost > 3 with PPM4(or PPMX or WENOZ)+FOFC
      if (use_fofc && indcs.ng < 4) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "FOFC and " << xorder << " reconstruction requires at "
          << "least 4 ghost zones, but <mesh>/nghost=" << indcs.ng << std::endl;
        std::exit(EXIT_FAILURE);
      }
      if (xorder.compare("ppm4") == 0) {
        recon_method = ReconstructionMethod::ppm4;
      } else if (xorder.compare("ppmx") == 0) {
        recon_method = ReconstructionMethod::ppmx;
      } else if (xorder.compare("wenoz") == 0) {
        recon_method = ReconstructionMethod::wenoz;
      }
    } else {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<hydro> reconstruct = '" << xorder << "' not implemented"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }

    // select Riemann solver (no default). Test for compatibility of options
    std::string rsolver = pin->GetString("hydro","rsolver");
    // Special relativistic dynamic solvers
    if (pmy_pack->pcoord->is_special_relativistic) {
      if (evolution_t.compare("dynamic") == 0) {
        if (rsolver.compare("llf") == 0) {
          rsolver_method = Hydro_RSolver::llf_sr;
        } else if (rsolver.compare("hlle") == 0) {
          rsolver_method = Hydro_RSolver::hlle_sr;
        } else if (rsolver.compare("hllc") == 0) {
          rsolver_method = Hydro_RSolver::hllc_sr;
        // Error for anything else
        } else {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "<hydro> rsolver = '" << rsolver
                    << "' not implemented for SR dynamics" << std::endl;
          std::exit(EXIT_FAILURE);
        }
      } else {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "kinematic dynamics not implemented for SR" <<std::endl;
        std::exit(EXIT_FAILURE);
      }

    // General relativistic dynamic solvers
    } else if (pmy_pack->pcoord->is_general_relativistic) {
      if (evolution_t.compare("dynamic") == 0) {
        if (rsolver.compare("llf") == 0) {
          rsolver_method = Hydro_RSolver::llf_gr;
        } else if (rsolver.compare("hlle") == 0) {
          rsolver_method = Hydro_RSolver::hlle_gr;
        // Error for anything else
        } else {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "<hydro> rsolver = '" << rsolver
                    << "' not implemented for GR dynamics" << std::endl;
          std::exit(EXIT_FAILURE);
        }
      } else {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "kinematic dynamics not implemented for GR" <<std::endl;
        std::exit(EXIT_FAILURE);
      }

    // Non-relativistic dynamic solvers
    } else if (evolution_t.compare("dynamic") == 0) {
      // LLF solver
      if (rsolver.compare("llf") == 0) {
        rsolver_method = Hydro_RSolver::llf;
      // HLLE solver
      } else if (rsolver.compare("hlle") == 0) {
        rsolver_method = Hydro_RSolver::hlle;
      // HLLC solver
      } else if (rsolver.compare("hllc") == 0) {
        if (peos->eos_data.is_ideal) {
          rsolver_method = Hydro_RSolver::hllc;
        } else {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "<hydro>/rsolver = hllc cannot be used with "
                    << "isothermal EOS" << std::endl;
          std::exit(EXIT_FAILURE);
        }
      // LHLLC solver
      } else if (rsolver.compare("lhllc") == 0) {
        if (peos->eos_data.is_ideal) {
          rsolver_method = Hydro_RSolver::lhllc;
        } else {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "<hydro>/rsolver = lhllc cannot be used with "
                    << "isothermal EOS" << std::endl;
          std::exit(EXIT_FAILURE);
        }
      // AUSMPUP solver
      } else if (rsolver.compare("ausmpup") == 0) {
        if (peos->eos_data.is_ideal) {
          rsolver_method = Hydro_RSolver::ausmpup;
          peos->eos_data.ausm_mcut = pin->GetOrAddReal("hydro","ausm_mcut",1.0e-13);
          peos->eos_data.ausm_mcut_p = pin->GetOrAddReal("hydro","ausm_mcut_p",1.0);
        } else {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "<hydro>/rsolver = ausmpup cannot be used with "
                    << "isothermal EOS" << std::endl;
          std::exit(EXIT_FAILURE);
        }
      // Roe solver
      } else if (rsolver.compare("roe") == 0) {
        // The Roe solver linearizes the flux Jacobian about a Roe-averaged state whose
        // construction assumes an ideal gas throughout (see RoeFluxAdb, which is written
        // entirely in terms of gm1). Substituting a local Gamma_1 would NOT give a valid
        // Roe average: the linearized matrix would no longer satisfy the jump condition
        // F_R - F_L = A (U_R - U_L), which is the defining property of the scheme, and
        // shock speeds would be silently wrong. A correct general-EOS Roe solver needs
        // Vinokur-Montagne averaging, which is not implemented. Refuse instead.
        if (peos->eos_data.IsGeneral()) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "<hydro>/rsolver = roe is not supported with "
                    << "<hydro>/eos = general: the Roe average is only defined for an "
                    << "ideal gas. Use llf, hlle, hllc, lhllc or ausmpup."
                    << std::endl;
          std::exit(EXIT_FAILURE);
        }
        rsolver_method = Hydro_RSolver::roe;
      // Error for anything else
      } else {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "<hydro> rsolver = '" << rsolver << "' not implemented"
                  << " for dynamic problems (use llf, hlle, hllc, lhllc, ausmpup or roe)"
                  << std::endl;
        std::exit(EXIT_FAILURE);
      }

    // Non-relativistic kinematic solvers
    } else {
      // Advect solver
      if (rsolver.compare("advect") == 0) {
        rsolver_method = Hydro_RSolver::advect;
      } else {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "<hydro> rsolver = '" << rsolver << "' not implemented"
                  << " for kinematic problems" << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }

    // Final memory allocations
    {
      // allocate second registers, fluxes
      auto &indcs = pmy_pack->pmesh->mb_indcs;
      int ncells1 = indcs.nx1 + 2*(indcs.ng);
      int ncells2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
      int ncells3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
      Kokkos::realloc(u1,       nmb, (nhydro+nscalars), ncells3, ncells2, ncells1);
      Kokkos::realloc(uflx.x1f, nmb, (nhydro+nscalars), ncells3, ncells2, ncells1);
      Kokkos::realloc(uflx.x2f, nmb, (nhydro+nscalars), ncells3, ncells2, ncells1);
      Kokkos::realloc(uflx.x3f, nmb, (nhydro+nscalars), ncells3, ncells2, ncells1);

      // allocate array of flags used with FOFC
      if (use_fofc) {
        Kokkos::realloc(fofc,  nmb, ncells3, ncells2, ncells1);
        // the trial state carries the scalars under <hydro>/dual_energy
        Kokkos::realloc(utest, nmb, nhydro + (dual.on ? nscalars : 0), ncells3, ncells2,
                        ncells1);
        // per-cell FOFC flag count for the `hydro_fofc` output variable (hydro.hpp)
        Kokkos::realloc(fofc_cnt, nmb, ncells3, ncells2, ncells1);
        Kokkos::deep_copy(fofc_cnt, 0.0);
        // the general-EOS single-state LLF fallback in hydro_fofc.cpp indexes wder;
        // fail loudly here rather than read a 1x1x1x1 placeholder on the device
        if (peos->eos_data.IsGeneral() &&
            (wder.extent_int(0) != nmb || wder.extent_int(4) != ncells1)) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "<hydro>/fofc=true with a general EOS, but the "
                    << "derived-variable array wder is not allocated" << std::endl;
          std::exit(EXIT_FAILURE);
        }
      }
    }
  }
}

//----------------------------------------------------------------------------------------
// destructor

Hydro::~Hydro() {
  if (sbf_on && global_variable::my_rank == 0) {
    std::cout << "<hydro>/split_bval_fast: energy-only refreshes " << sbf_nfast
              << ", full refreshes " << sbf_nfull << " (rank 0)" << std::endl;
  }
  if (pam != nullptr) {delete pam;}
  if (pmlat != nullptr) {delete pmlat;}
  if (pravg != nullptr) {delete pravg;}
  delete peos;
  delete pbval_u;
  if (pbval_fs != nullptr) {delete pbval_fs;}
  if (pbval_fofc != nullptr) {delete pbval_fofc;}
  if (pseamfs != nullptr) {delete pseamfs;}
  if (pbval_ml != nullptr) {delete pbval_ml;}
  if (mlat_own_rec && pmlfs != nullptr) {delete pmlfs;}
  if (pvisc != nullptr) {delete pvisc;}
  if (pcond != nullptr) {delete pcond;}
  if (psrc != nullptr) {delete psrc;}
}

} // namespace hydro
