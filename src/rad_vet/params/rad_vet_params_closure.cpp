//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_params_closure.cpp
//! \brief keys of the closure: rays, boundary emission.
//!
//!  called from: rad_vet.cpp, rays/sc_cart_setup.cpp

#include <math.h>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "utils/recipe.hpp"

namespace radvet {


//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::VetBcEmit
//! \brief the rays entering at the current inner x1 face take its emission: a Marshak
//! face (outflow: nothing enters)

bool RadiationVet::VetBcEmit() const {
  return (ibc_x1min == VET_IBC_OUTFLOW) || (ibc_x1min == VET_IBC_MARSHAK);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ReadClosureKeys
//! \brief the closure: the rays

void RadiationVet::ReadClosureKeys(ParameterInput *pin) {
  // closure
  vet_sc = false;
  vet_ncall = 0.0;
  vray_ready = false;
  // C, the only scheme (CheckKeys accepts its keys only at these values): the moments
  // stay the state (E, cell F); their face fluxes take the half ranges of the gd rays,
  // swept as a time-dependent closure with SDIRK2 stages (backward Euler under
  // time_scheme = be), I^0 the first build's steady sweep
  vgd_tds2 = true;
  // rays_td_old (read only when named, device): host: the lag of the lines' old light,
  // two sets of it in the stage-2 build, in host memory (TrkLagBack); the cells' states
  // stay on the device
  if (pin->DoesParameterExist("rad_vet", "rays_td_old")) {
    const std::string to = pin->GetString("rad_vet", "rays_td_old");
    if (to != "host" && to != "device") {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "<rad_vet>/rays_td_old = " << to << ": name host or device"
        << std::endl;
      std::exit(EXIT_FAILURE);
    }
    trk_lagh = (to == "host");
  }
  // rays_td_init = static (default, equilibrium starts: stars, prod): I^0 the first
  // build's steady sweep; local (time-evolving tests: switched-on sources, pulses):
  // I^0_d = the cell's E, isotropic. A restart file with I^n starts from it (TrkTdInit).
  // The older name hrflux_rays_td_init is read as it (NOTE); not both
  {
    const bool nw = pin->DoesParameterExist("rad_vet","rays_td_init");
    const bool od = pin->DoesParameterExist("rad_vet","hrflux_rays_td_init");
    if (nw && od) {
      std::cout << "### FATAL ERROR <rad_vet> rays_td_init and its older name "
                << "hrflux_rays_td_init both named" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (nw || od) {
      const char *k = nw ? "rays_td_init" : "hrflux_rays_td_init";
      const std::string ti = pin->GetString("rad_vet", k);
      vgd_tdloc = (ti == "local");
      if (!vgd_tdloc && ti != "static") {
        std::cout << "### FATAL ERROR <rad_vet>/" << k << " = '" << ti << "': name static "
                  << "or local" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      if (od && global_variable::my_rank == 0) {
        std::cout << "### NOTE <rad_vet>/hrflux_rays_td_init is read as rays_td_init"
                  << std::endl;
      }
    }
  }
  if (!sph_geom) {
    vet_sc = true;   // a Cartesian mesh (rays/sc_cart_setup.cpp)
  } else {
    // spherical polar, cubed sphere (rays/sc_source.cpp)
    vgd_on = VetCurvedRays(pin);
  }
  {
    // the lines (rays/sc_trk.cpp): ray_trk_nc, _npsi, _nt the line set, ray_trk_store GB
    // of light per batch, ray_trk_leaves the runs of lines added as a tree (>= the ranks)
    if (pin->DoesParameterExist("rad_vet","ray_trk_ang")) {
      trk_angn = true;
      trk_ang = pin->GetReal("rad_vet","ray_trk_ang");
    }
    {
      // ray_trk_ang: the angle (radians) between the lines a cell sees near its horizon;
      // the tangent lines follow from it and the mesh (TrkSetup).  ray_trk_nt names them
      // instead (the angle is then not read): 0 a tangent family for two shells (_nta
      // azimuths), -1 a family a shell, both with exact shell volumes, their azimuths turned
      // from family to family; > 0 strata in p.  _nc, _npsi: the core lines; _lock: core strata that share a direction and
      // split the cell
      const char *nm[5] = {"ray_trk_nc", "ray_trk_npsi", "ray_trk_nt", "ray_trk_nta",
                           "ray_trk_lock"};
      for (int a = 0; a < 5; ++a) {
        if (pin->DoesParameterExist("rad_vet",nm[a])) {
          trk_set[a] = pin->GetInteger("rad_vet",nm[a]);
          if (a == 2) {trk_ntn = true;}
          if (a < 2) {trk_ncn = true;}
        }
      }
      if (!(trk_ang > 0.0) || (!trk_ntn && trk_set[3] > 0)) {
        std::cout << "### FATAL ERROR in " << __FILE__ << std::endl
                  << "<rad_vet>/ray_trk: ray_trk_ang > 0; ray_trk_nta only with ray_trk_nt"
                  << std::endl;
        std::exit(EXIT_FAILURE);
      }
      if (trk_set[2] == 0 && trk_set[3] == 0) {trk_set[3] = 8;}
      if (pin->DoesParameterExist("rad_vet","ray_trk_old")) {
        trk_old = pin->GetInteger("rad_vet","ray_trk_old");
        if (trk_old != 0 && trk_old != 3) {
          std::cout << "### FATAL ERROR in " << __FILE__ << std::endl
                    << "<rad_vet>/ray_trk_old = 3 or 0" << std::endl;
          std::exit(EXIT_FAILURE);
        }
      }
      // ray_trk_wall (read only when named, false; TEST; with ray_trk_old: ray_trk_sf only, a
      // past state holds the E and dS/dE its shared values are made of): the lines read S
      // from values shared by the cells that touch there (rays/sc_trk.cpp, TrkNodes)
      if (pin->DoesParameterExist("rad_vet","ray_trk_wall")) {
        trk_wall = pin->GetBoolean("rad_vet","ray_trk_wall");
        // ray_trk_sf (TEST): those values from the light at the faces (sc_trk_face.cpp)
        if (pin->DoesParameterExist("rad_vet","ray_trk_sf")) {
          trk_sf = trk_wall && pin->GetBoolean("rad_vet","ray_trk_sf");
          const char *fl = std::getenv("TRK_FL"), *kd = std::getenv("TRK_KD");
          trk_fl = trk_sf && (fl == nullptr || std::atoi(fl) != 0);
          cln_kdon = kd != nullptr && std::atoi(kd) > 0;
          const char *ld = std::getenv("TRK_LD");
          trk_ld = trk_sf && ld != nullptr && std::atoi(ld) > 0;
          cln_ffon = (std::getenv("TRK_FF") != nullptr);
          cln_ffdon = trk_fl && cln_ffon && std::atoi(std::getenv("TRK_FF")) > 1;
          cln_fqon = (std::getenv("TRK_EQ") != nullptr);
          cln_sf_ch = trk_fl ? CLN_NSF : 0;
          for (auto &b : pin->block) {
            for (auto &l : b.line) {
              if (b.block_name == "rad_vet" && l.param_name == "ray_trk_sf" &&
                  !l.rst.empty()) {
                cln_sf_rst = ParameterInput::SameValue(l.rst, "true");
              }
            }
          }
        }
        if (trk_wall && !trk_sf && trk_old != 0) {
          std::cout << "### FATAL ERROR in " << __FILE__ << std::endl
                    << "<rad_vet>/ray_trk_wall without ray_trk_sf needs ray_trk_old = 0" << std::endl;
          std::exit(EXIT_FAILURE);
        }
        if (trk_ld && trk_old != 0) {   // (a past state holds no depths between the centres)
          std::cout << "### FATAL ERROR in " << __FILE__ << std::endl
                    << "TRK_LD needs <rad_vet>/ray_trk_old = 0" << std::endl;
          std::exit(EXIT_FAILURE);
        }
      }
      trk_hold = pin->GetOrAddReal("rad_vet", "ray_trk_hold", trk_hold);
      trk_holdr = pin->GetOrAddReal("rad_vet", "ray_trk_hold_r", trk_holdr);
      // (into the restart file's deck: the same bits on another number of ranks)
      trk_leaves = pin->GetOrAddInteger("rad_vet","ray_trk_leaves",trk_leaves);
      if (pin->DoesParameterExist("rad_vet","ray_trk_shell")) {
        trk_shell = pin->GetBoolean("rad_vet","ray_trk_shell");
      }
      // ray_trk_own (read only when named, -1): below this shell of the mesh every shell
      // has a family of tangents of its own, above it two shells share one; -1: below
      // the first rung (the photosphere), everywhere without one; 0: nowhere
      trk_own = -1;
      if (pin->DoesParameterExist("rad_vet","ray_trk_own")) {
        trk_own = pin->GetInteger("rad_vet","ray_trk_own");
      }
      // ray_trk_merge (read only when named, false): lines merge on their way
      // out above the photosphere, on faces ang^2 apart in ln r (rays/sc_trk_geo.hpp, Merge)
      if (pin->DoesParameterExist("rad_vet","ray_trk_merge")) {
        trk_merge = pin->GetBoolean("rad_vet","ray_trk_merge");
      }
      if (TrkPhoto()) {
        if (pin->DoesParameterExist("rad_vet","ray_trk_thin")) {
          trk_thin = pin->GetBoolean("rad_vet","ray_trk_thin");
        }
        pin_trk_ = pin;
        trk_rung = pin->GetOrAddInteger("rad_vet","ray_trk_rung_now",-2);
        trk_rungl = pin->GetOrAddInteger("rad_vet","ray_trk_rung_line",-2);
      }
      if (pin->DoesParameterExist("rad_vet","ray_trk_store")) {
        trk_store = pin->GetReal("rad_vet","ray_trk_store");
      }
    }
    // closure_line_ratio (read only when named, true): the closure's
    // course in time by the light's size and the ratios to it, not by the raw moments
    // (ClosureLine).  Free in the settled state (evolved m35, steps 25 to 48: .990 s a step
    // with it, .995 without); the first steps after a change of rays take 4 % more
    cln_lrat = true;
    if (pin->DoesParameterExist("rad_vet","closure_line_ratio")) {
      cln_lrat = pin->GetBoolean("rad_vet","closure_line_ratio");
    }
    // ray_face_own (read only when named, true): FaceBracket fits the half ranges to the
    // rays' own face sum (RayFace), not RayFaceDepth's blend with the cells' fluxes
    cln_rfown = true;
    if (pin->DoesParameterExist("rad_vet","ray_face_own")) {
      cln_rfown = pin->GetBoolean("rad_vet","ray_face_own");
    }
    // ray_trk: 3 = the booked face sum, face_in off; no donors' E_old blend (bit 4): J is
    // the cell mean, which E tracks, so the blend would only move E off J
    cln_rfmask = 3;
  }
  if (sph_geom) {
    // Athena++ x2rat / x3rat (not AthenaK keys) noted for VetRayInit
    for (const char *rk : {"x2rat", "x3rat"}) {
      if (pin->DoesParameterExist("mesh", rk) && pin->GetReal("mesh", rk) != 1.0) {
        vray_rat_keys += std::string(" mesh/") + rk + " = " + pin->GetString("mesh", rk);
      }
    }
    cln_cssc = pmy_pack->pmesh->use_cubed_sphere && vgd_on;
  }
}

}  // namespace radvet
