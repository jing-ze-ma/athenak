//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_params_implicit.cpp
//! \brief keys of the implicit transport (ImplicitInit) and of its IMEX stages
//! (Time2Init).

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "hydro/hydro_am.hpp"
#include "mhd/mhd.hpp"
#include "rad_vet/rad_vet.hpp"
#include "utils/imex_sdirk2.hpp"
#include "utils/recipe.hpp"

namespace radvet {

namespace {

//----------------------------------------------------------------------------------------
//! \fn ImplBCFromString
//! \brief x1 boundary type of the implicit solve from its key; auto: from the mesh flag

int ImplBCFromString(const std::string &s, const BoundaryFlag mbc) {
  if (s.compare("auto") == 0) {
    if (mbc == BoundaryFlag::periodic) return VET_IBC_PERIODIC;
    if (mbc == BoundaryFlag::reflect) return VET_IBC_REFLECT;
    return VET_IBC_MARSHAK;
  }
  if (s.compare("marshak") == 0) return VET_IBC_MARSHAK;
  if (s.compare("flux") == 0) return VET_IBC_FLUX;
  if (s.compare("reflect") == 0) return VET_IBC_REFLECT;
  if (s.compare("periodic") == 0) return VET_IBC_PERIODIC;
  if (s.compare("efix") == 0) return VET_IBC_EFIX;
  if (s.compare("outflow") == 0) return VET_IBC_OUTFLOW;
  std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
    << std::endl << "<rad_vet>/implicit_bc_x1min|max = '" << s << "' is not a valid "
    << "choice (auto | marshak | flux | reflect | periodic | efix | outflow (scheme = "
    << "clean))" << std::endl;
  std::exit(EXIT_FAILURE);
  return VET_IBC_MARSHAK;
}

//----------------------------------------------------------------------------------------
//! \fn ImplFatal
//! \brief fatal-error exit with a message

void ImplFatal(const std::string &msg) {
  std::cout << "### FATAL ERROR in " << __FILE__ << std::endl << msg << std::endl;
  std::exit(EXIT_FAILURE);
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ImplicitInit
//! \brief reads and checks the implicit-transport keys, allocates the face and work
//! arrays.  Called at the end of the constructor.

void RadiationVet::ImplicitInit(ParameterInput *pin) {
  // time_scheme follows the integrator: sdirk2 (rk2, every mesh, poles too), else be
  // (every step the sdirk2 path's backward-Euler solve). Named with the other value:
  // FATAL (recipe::Rule)
  {const std::string integ = pin->DoesParameterExist("time","integrator") ?
                             pin->GetString("time","integrator") : "rk2";
  const bool h2ok = (integ.compare("rk2") == 0);
  recipe::Rule(pin, "rad_vet", "time_scheme", h2ok ? "sdirk2" : "be");
  pin->SetString("rad_vet", "time_scheme", h2ok ? "sdirk2" : "be");
  t2_beonly = !h2ok;}
  trans_on = false;
  trans_x3 = false;
  impl_cfl = pin->GetOrAddReal("rad_vet","implicit_cfl",-1.0);
  // the stage residual that stops the run (without dt_retry)
  impl_res_fatal = 1.0e-2;
  RV_REALLOC(pos_cnt_d, VET_POS_N);
  Kokkos::deep_copy(pos_cnt_d, 0.0);
  marshak_q = 0.5;
  {  // implicit_hold: inert unless a pgen marks hold_m
    {
      auto &idh = pmy_pack->pmesh->mb_indcs;
      const int nh1 = idh.nx1 + 2*idh.ng;
      const int nh2 = (idh.nx2 > 1) ? (idh.nx2 + 2*idh.ng) : 1;
      const int nh3 = (idh.nx3 > 1) ? (idh.nx3 + 2*idh.ng) : 1;
      const int nmh = std::max(pmy_pack->nmb_thispack, pmy_pack->pmesh->nmb_maxperrank);
      RV_REALLOC(hold_m, nmh, nh3, nh2, nh1);
      Kokkos::deep_copy(hold_m, 0.0);
    }
  }

  auto &mbcs = pmy_pack->pmesh->mesh_bcs;
  ibc_x1min = ImplBCFromString(
      pin->GetOrAddString("rad_vet","implicit_bc_x1min","auto"),
      mbcs[static_cast<int>(BoundaryFace::inner_x1)]);
  ibc_x1max = ImplBCFromString(
      pin->GetOrAddString("rad_vet","implicit_bc_x1max","auto"),
      mbcs[static_cast<int>(BoundaryFace::outer_x1)]);
  // transverse boundaries (read only when named; auto: periodic or reflect)
  {
    auto tbc = [&](const char *key, const BoundaryFace f) -> int {
      const bool per = (mbcs[static_cast<int>(f)] == BoundaryFlag::periodic);
      std::string v = "auto";
      if (pin->DoesParameterExist("rad_vet", key)) {v = pin->GetString("rad_vet", key);}
      if (v.compare("auto") == 0) {return per ? VET_IBC_PERIODIC : VET_IBC_REFLECT;}
      int r = -1;
      if (v.compare("reflect") == 0) {r = VET_IBC_REFLECT;}
      if (v.compare("marshak") == 0) {r = VET_IBC_MARSHAK;}
      // zero-gradient outgoing flux, x2 faces only
      if (v.compare("outflow") == 0 && (f == BoundaryFace::inner_x2 ||
                                        f == BoundaryFace::outer_x2)) {
        r = VET_IBC_OUTFLOW;
      }
      if (v.compare("flux") == 0 && (f == BoundaryFace::inner_x2 ||
                                     f == BoundaryFace::outer_x2)) {r = VET_IBC_X2FLUX;}
      if (r < 0 || per) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "<rad_vet>/" << key << " = '" << v << "': auto | reflect | "
          << "marshak (| outflow | flux on x2), the last ones on a NON-periodic mesh face"
          << std::endl;
        std::exit(EXIT_FAILURE);
      }
      return r;
    };
    ibc_x2min = tbc("implicit_bc_x2min", BoundaryFace::inner_x2);
    ibc_x2max = tbc("implicit_bc_x2max", BoundaryFace::outer_x2);
    ibc_x3min = tbc("implicit_bc_x3min", BoundaryFace::inner_x3);
    ibc_x3max = tbc("implicit_bc_x3max", BoundaryFace::outer_x3);
  }
  iflux_x1min = pin->GetOrAddReal("rad_vet","implicit_flux_x1min",0.0);
  iflux_x1max = pin->GetOrAddReal("rad_vet","implicit_flux_x1max",0.0);
  iebath_x1min = pin->GetOrAddReal("rad_vet","implicit_ebath_x1min",0.0);
  iebath_x1max = pin->GetOrAddReal("rad_vet","implicit_ebath_x1max",0.0);
  // light that falls on an x1 end: the open x1 faces' row holds what of it goes straight
  // through apart (BathRows); the key tells a restart's reader that the file has its slots
  cln_bth = (ibc_x1min == VET_IBC_MARSHAK && iebath_x1min != 0.0) ||
            (ibc_x1max == VET_IBC_MARSHAK && iebath_x1max != 0.0) ||
            (pin->DoesParameterExist("rad_vet","implicit_beam_n") &&
             pin->GetInteger("rad_vet","implicit_beam_n") > 0);
  cln_bth_rst = pin->DoesParameterExist("rad_vet","ebath_split_rst") &&
                pin->GetBoolean("rad_vet","ebath_split_rst");
  if (cln_bth || cln_bth_rst) {pin->SetBoolean("rad_vet","ebath_split_rst",cln_bth);}
  if ((ibc_x1min == VET_IBC_PERIODIC) != (ibc_x1max == VET_IBC_PERIODIC)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet> implicit x1 boundaries: periodic must be set on BOTH "
      << "ends or neither" << std::endl;
    std::exit(EXIT_FAILURE);
  }

  auto &indcs = pmy_pack->pmesh->mb_indcs;
  trans_on = pmy_pack->pmesh->multi_d;
  trans_x3 = pmy_pack->pmesh->three_d;
  if (!trans_on && global_variable::my_rank == 0) {
    std::cout << "<rad_vet>: transport=implicit on a 1-D mesh is the x1 column solve"
              << std::endl;
  }
  if (pmy_pack->pmesh->multilevel) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet>/transport = implicit does not support SMR/AMR"
      << std::endl;
    std::exit(EXIT_FAILURE);
  }

  nstage = 1;
  bool other_sets_dt = (pin->DoesBlockExist("hydro") || pin->DoesBlockExist("mhd") ||
                        pin->DoesBlockExist("z4c") || pin->DoesBlockExist("particles"));
  sets_mesh_dt = (impl_cfl > 0.0) || (!other_sets_dt);

  int nmb = std::max((pmy_pack->nmb_thispack), (pmy_pack->pmesh->nmb_maxperrank));
  int ncells1 = indcs.nx1 + 2*(indcs.ng);
  int ncells2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
  int ncells3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
  RV_REALLOC(f0x1, nmb, ncells3, ncells2, ncells1+1);
  Kokkos::deep_copy(f0x1, 0.0);
  // cubed sphere: the spin slope follows <hydro|mhd>/am_vector
  for (const char *b : {"hydro", "mhd"}) {
    am_vec = am_vec || (cs_geom && pin->DoesParameterExist(b, "am_vector") &&
                        pin->GetBoolean(b, "am_vector"));
  }
  MemArenaInit(pin, nmb, VET_NIW, ncells3, ncells2, ncells1);
  Kokkos::deep_copy(iw, 0.0);
  if (trans_on) {
    RV_REALLOC(f0x2, nmb, ncells3, ncells2+1, ncells1);
    Kokkos::deep_copy(f0x2, 0.0);
    if (trans_x3) {
      RV_REALLOC(f0x3, nmb, ncells3+1, ncells2, ncells1);
      Kokkos::deep_copy(f0x3, 0.0);
    }
  }

  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet>: transport=implicit"
              << (trans_x3 ? " (3-D)" : (trans_on ? " (2-D)" : " (1-D)"))
              << " implicit_cfl=" << impl_cfl << " marshak_q=" << marshak_q
              << std::endl;
    std::cout << "         x1 boundaries: min=" << ibc_x1min << " max=" << ibc_x1max
              << " (0 marshak, 1 flux, 2 reflect, 3 periodic) flux_min=" << iflux_x1min
              << " flux_max=" << iflux_x1max << std::endl;
  }
  if (vet_sc) {ScCartInit(pin);}
  ImplBeamInit(pin);
  Time2Init(pin);
}

namespace {

const Real kT2G = imex_sdirk2::Gamma();   // shared tableau

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::Time2Init
//! \brief reads time_scheme (sdirk2 | be) and the time2_* keys, allocates the stage
//! state; be (t2_beonly) runs every step as the sdirk2 path's backward-Euler solve

void RadiationVet::Time2Init(ParameterInput *pin) {
  {
    std::string s = pin->GetString("rad_vet", "time_scheme");
    if (s != "be" && s != "sdirk2") {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<rad_vet>/time_scheme = '" << s
                << "' is not a choice (be | sdirk2)" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  if (t2_beonly && global_variable::my_rank == 0) {
    std::cout << "<rad_vet> time_scheme = be: the sdirk2 backward-Euler path on "
                 "every step" << std::endl;
  }
  std::string integ = pin->GetString("time", "integrator");
  if (!t2_beonly && integ.compare("rk2") != 0) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "<rad_vet>/time_scheme = sdirk2 needs <time>/integrator "
              << "= rk2 (its explicit part IS the Heun hydro)" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // stage coefficients (utils/imex_sdirk2.hpp): SDIRK2, no explicit K1 (Time2GasTime)
  {
    const imex_sdirk2::Tableau tb = imex_sdirk2::Make();
    t2_a21 = tb.a21;
    t2_w0 = tb.w0;
    t2_c31 = tb.c31;
    t2_c32 = tb.c32;
  }
  if (global_variable::my_rank == 0 && t2_abe > 0) {
    std::cout << "<rad_vet> time2_auto_be=" << t2_abe << ": after a stage fallback the "
              << "next 1, 2, 4, ... " << t2_abe << " steps take the backward-Euler redo "
              << "path at once" << std::endl;
  }

  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int nmb = std::max((pmy_pack->nmb_thispack), (pmy_pack->pmesh->nmb_maxperrank));
  int n1 = indcs.nx1 + 2*(indcs.ng);
  int n2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
  int n3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
  RV_REALLOC(t2k1, nmb, VET_T2_NK, n3, n2, n1);
  // (K2: shapes, StageScratch)
  t2k2 = DvceArray5D<Real>(static_cast<Real *>(nullptr), nmb, VET_T2_NK, n3, n2, n1);
  RV_REALLOC(t2inc, nmb, VET_T2_NK, n3, n2, n1);
  Kokkos::deep_copy(t2k1, 0.0);
  Kokkos::deep_copy(t2inc, 0.0);
  // the applied face fluxes, zero: none known (start, restart)
  RV_REALLOC(t2pf1, nmb, 3, n3, n2, n1);
  t2pf2 = DvceArray5D<Real>(static_cast<Real *>(nullptr), nmb, 3, n3, n2, n1);
  Kokkos::deep_copy(t2pf1, 0.0);
  t2pf1_ok = false;
  t2pf2_ok = false;
  RV_REALLOC(t2f1, nmb, n3, n2, n1+1);
  if (trans_on) {
    RV_REALLOC(t2f2, nmb, n3, n2+1, n1);
    if (trans_x3) {RV_REALLOC(t2f3, nmb, n3+1, n2, n1);}
  }
  // (vet_prev: no reader -- the restart record keeps its VET_T2_NVET channels as zeros,
  // a restart's are read past; was 2 x 6 Reals per ghosted cell with dt_retry's copy)
  vet_prev = DvceArray5D<Real>();
  t2_ok = false;
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> time_scheme=sdirk2 (g=" << kT2G << "; first step, restarts "
              << "without the slope and failed stages take backward Euler)" << std::endl;
  }
}

}  // namespace radvet
