//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_params_closure.cpp
//! \brief keys of the closure: rays, boundary emission.
//!
//!  called from: rays/lc_walk.hpp (VetBcEmit), rays/ray_setup_cart.cpp (VetBcEmit),
//!  rad_vet.cpp (ReadClosureKeys)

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
  vet_cart = false;
  vet_ncall = 0.0;
  vray_ready = false;
  // C, the only scheme (CheckKeys accepts its keys only at these values): the moments
  // stay the state (E, cell F); their face fluxes take the half ranges of the gd rays,
  // swept as a time-dependent closure with SDIRK2 stages (backward Euler under
  // time_scheme = be), I^0 the first build's steady sweep
  vgd_tds2 = true;
  ReadLocalClosure(pin);   // (closure = m1 | fld: no rays)
  if (cln_loc) return;
  // rays_td_init = static (default, equilibrium starts: stars, prod): I^0 the first
  // build's steady sweep; local (time-evolving tests: switched-on sources, pulses):
  // I^0_d = the cell's E, isotropic. A restart file with I^n starts from it (LcTdInit).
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
        std::cout << "### FATAL ERROR <rad_vet>/" << k << " = '" << ti
                  << "': name static "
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
    vet_cart = true;   // a Cartesian mesh (rays/ray_setup_cart.cpp)
  } else {
    // spherical polar, cubed sphere (rays/ray_source.cpp)
    vgd_on = VetCurvedRays(pin);
  }
  {
    // the lines (rays/lc_setup.cpp): ray_lc_nc, _npsi, _nta the line set, ray_lc_store
    // GB of light per batch, ray_lc_leaves the runs of lines added as a tree (0: a rank
    // each)
    if (pin->DoesParameterExist("rad_vet","ray_lc_ang")) {
      lc_ang = pin->GetReal("rad_vet","ray_lc_ang");
    }
    {
      // ray_lc_ang: the angle (radians) between the lines a cell sees near its horizon;
      // the tangent lines follow from it and the mesh (LcSetup), with ray_lc_nta
      // azimuths a family where that is named.  _nc, _npsi: the lines from the base
      const char *nm[3] = {"ray_lc_nc", "ray_lc_npsi", "ray_lc_nta"};
      int *to[3] = {&lc_set[0], &lc_set[1], &lc_nta};
      for (int a = 0; a < 3; ++a) {
        if (pin->DoesParameterExist("rad_vet",nm[a])) {
          *to[a] = pin->GetInteger("rad_vet",nm[a]);
          if (a < 2) {lc_ncn = true;}
        }
      }
      if (!(lc_ang > 0.0) || lc_nta < 0) {
        std::cout << "### FATAL ERROR in " << __FILE__ << std::endl
                  << "<rad_vet>/ray_lc_ang > 0, ray_lc_nta >= 0" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      if (pin->DoesParameterExist("rad_vet","ray_lc_old")) {
        lc_old = pin->GetInteger("rad_vet","ray_lc_old");
        if (lc_old != 0 && lc_old != 3) {
          std::cout << "### FATAL ERROR in " << __FILE__ << std::endl
                    << "<rad_vet>/ray_lc_old = 3 or 0" << std::endl;
          std::exit(EXIT_FAILURE);
        }
      }
      lc_hold = pin->GetOrAddReal("rad_vet", "ray_lc_hold", lc_hold);
      lc_holdr = pin->GetOrAddReal("rad_vet", "ray_lc_hold_r", lc_holdr);
      if (pin->DoesParameterExist("rad_vet", "ray_lc_past")) {
        lc_past = pin->GetInteger("rad_vet", "ray_lc_past");
        if (lc_past < 0 || lc_past > 8) {
          std::cout << "### FATAL ERROR in " << __FILE__ << std::endl
                    << "<rad_vet>/ray_lc_past not in 0 .. 8" << std::endl;
          std::exit(EXIT_FAILURE);
        }
      }
      // (into the restart file's deck: a named number is kept on other ranks)
      lc_leaves = pin->GetOrAddInteger("rad_vet","ray_lc_leaves",lc_leaves);
      if (pin->DoesParameterExist("rad_vet","ray_lc_shell")) {
        lc_shell = pin->GetBoolean("rad_vet","ray_lc_shell");
      }
      if (vgd_slab != 1) {
        pin_lc_ = pin;
        // (at_12_15: shells)
        if (pin->DoesParameterExist("rad_vet", "ray_lc_rim_now")) {
          std::string s = pin->GetString("rad_vet", "ray_lc_rim_now");
          for (size_t a = s.find('_'); a != std::string::npos; a = s.find('_', a + 1)) {
            lc_rim.push_back(std::stoi(s.substr(a + 1)));
          }
          lc_rimk = true;
        }
      }
      if (pin->DoesParameterExist("rad_vet","ray_lc_store")) {
        lc_store = pin->GetReal("rad_vet","ray_lc_store");
      }
    }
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
