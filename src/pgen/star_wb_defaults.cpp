//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_wb_defaults.cpp
//! \brief recipe::PgenEarlyDefaults of the
//! star_vet and ry_per_accretor builds (src/CMakeLists.txt links this file for those
//! two problems; deep_hot_jupiter_rt has its own, every other pgen the no-op
//! early_defaults_none.cpp).  The x1 well-balanced reconstruction of every star_vet
//! and accretor production deck:
//!   <fluid>/wellbalance_dynamic = true, <fluid>/wb_x1 = true, <fluid>/wb_option =
//! polytropic on the cubed sphere or the spherical-polar mesh.  Rules as every recipe
//! default: only when recipe::NewDefaults(pin) (fresh start);
//! a named key always wins (wellbalance_dynamic named false: nothing is added); the value
//! is recorded (GetOrAdd) so the run's restarts carry it; each decision is logged in the
//! start-up defaults block.  A restart whose input lacks a key keeps the old default
//! (off). <fluid>/wb_rmax is NOT defaulted (per-deck radius; 0 = WB everywhere).
//! star_vet with <rad_vet> also: StarStartDefaults (the balanced start, one package) and
//! StarLayerDefaults (the numbers of a damping layer the deck asks for).

#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "utils/recipe.hpp"

namespace recipe {

namespace {
using AddFn = std::function<void(const std::string &, const char *, const std::string &,
                                 const std::string &)>;

[[noreturn]] void Stop(const std::string &msg) {
  if (global_variable::my_rank == 0) {
    std::cout << "### FATAL ERROR in " << __FILE__ << std::endl << msg << std::endl;
  }
  std::exit(EXIT_FAILURE);
}

std::string Num(const Real x) {
  std::ostringstream os;
  os.precision(17);
  os << x;
  return os.str();
}

//----------------------------------------------------------------------------------------
//! \fn void StarStartDefaults()
//! \brief the balanced start, one package on spherical polar: the newton balance pinned
//! at the anchor with the run's own reference force and wall ghosts (star_ic_balance_pin
//! = anchor, _aref_share, _ghost), then 3 rounds of star_ic_equil (last_march, accel).
//! Left out as a whole where the deck names another start (star_ic_balance = false,
//! star_ic_balance_t other than newton); a named key that breaks a part of it stops the
//! run unless the deck also names that part.

void StarStartDefaults(ParameterInput *pin, const AddFn &add) {
  const std::string pb = "problem";
  auto named = [&](const char *k) {return pin->DoesParameterExist("problem", k);};
  if (!pin->GetBoolean(pb, "star_ic_balance") ||
      pin->GetString(pb, "star_ic_balance_t") != "newton") {
    Log("<problem>/star_ic_balance_pin, _ghost, star_ic_aref_share, star_ic_equil: the "
        "balanced start is left out (the deck names another start)");
    return;
  }
  const std::string why = " (the balanced start of a fresh star)";
  if (named("star_ic_balance_pin") && !named("star_ic_aref_share") &&
      pin->GetString(pb, "star_ic_balance_pin") != "anchor") {
    Stop("problem/star_ic_balance_pin = " + pin->GetString(pb, "star_ic_balance_pin") +
         " does not go with the default star_ic_aref_share = true (the newton balance "
         "may not converge).  Leave star_ic_balance_pin out (anchor), or name "
         "problem/star_ic_aref_share too (false: the old reference force)");
  }
  if (!named("star_ic_equil")) {
    std::string bad;
    if (pin->GetString("rad_vet", "steady_init") != "steady") {
      bad = "rad_vet/steady_init = " + pin->GetString("rad_vet", "steady_init");
    } else if (named("star_ic_rad_atm_post") ?
               pin->GetBoolean(pb, "star_ic_rad_atm_post") :
               (named("star_ic_rad_atm_force") &&
                pin->GetString(pb, "star_ic_rad_atm_force") == "module")) {
      bad = "problem/star_ic_rad_atm_post = true (the default with "
            "star_ic_rad_atm_force = module)";
    }
    if (!bad.empty()) {
      Stop(bad + " does not go with the default problem/star_ic_equil = true.  Leave it "
           "out, or name problem/star_ic_equil = false");
    }
  }
  add(pb, "star_ic_balance_pin", "anchor", why);
  add(pb, "star_ic_aref_share", "true", why);
  add(pb, "star_ic_balance_ghost", "true", why);
  add(pb, "star_ic_equil", "true", why);
  if (pin->GetBoolean(pb, "star_ic_equil")) {
    add(pb, "star_ic_equil_last_march", "true", why);
    add(pb, "star_ic_equil_accel", "true", why);
    add(pb, "star_ic_equil_maxit", "3", why);
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real StarColumnFlux()
//! \brief F_r of the column file (r rho eint F_r ...) at r: r^2 F_r linear in r

Real StarColumnFlux(const std::string &fn, const Real r) {
  std::ifstream f(fn);
  std::string line;
  Real r0 = 0.0, f0 = 0.0, a, b, c, d;
  bool have = false;
  while (std::getline(f, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream ss(line);
    if (!(ss >> a >> b >> c >> d)) continue;
    if (have && a >= r && r0 <= r) {
      const Real w = (r - r0)/(a - r0);
      return ((1.0 - w)*r0*r0*f0 + w*a*a*d)/(r*r);
    }
    r0 = a;
    f0 = d;
    have = true;
  }
  Stop("rad_vet/implicit_flux_x1min: no default, problem/star_ic_file = '" + fn +
       "' cannot be read or does not reach the bottom of the mesh, r = " + Num(r));
}

//----------------------------------------------------------------------------------------
//! \fn void StarLayerDefaults()
//! \brief the numbers of the damping layer, from the star, when the deck asks for one:
//! mesh/x1_head_n > 0 (attached below x1min) or any problem/star_damp_* key (inside);
//! star_damp_n <= 0 named: no layer.  Attached: x1_head_d = 1.5 lambda_g (StarDampSetup's
//! depth at x1min, with star_damp_d, star_damp_l where named); the deck's nx1 is the
//! star's own grid, so the head's cells are added to <mesh> and <meshblock>/nx1 -- unless
//! x1_head_d is named (then nx1 holds them already; mesh/x1_head_add = true | false names
//! the choice); hydro/merge_lat_f named alone merges the head (merge_lat_rc = x1min).
//! Both: implicit_flux_x1min = the column's own F_r at the bottom of the mesh.
//! star_damp_n itself needs the EOS: StarDampSetup.

void StarLayerDefaults(ParameterInput *pin, const AddFn &add) {
  auto named = [pin](const char *b, const char *k) {
    return pin->DoesParameterExist(b, k);
  };
  const int nh = named("mesh", "x1_head_n") ? pin->GetInteger("mesh", "x1_head_n") : 0;
  bool ask = (nh > 0);
  for (const char *k : {"star_damp_n", "star_damp_head", "star_damp_gmax", "star_damp_d",
                        "star_damp_l"}) ask = ask || named("problem", k);
  if (!ask) return;
  const std::string why = " (from the star: the deck asks for a damping layer)";
  const Real x1min = pin->GetReal("mesh", "x1min");
  Real rin = x1min;
  if (nh > 0) {
    const bool dnamed = named("mesh", "x1_head_d");
    const bool added = named("mesh", "x1_head_add") ?
                       pin->GetBoolean("mesh", "x1_head_add") : !dnamed;
    if (added) {
      const int n1 = pin->GetInteger("mesh", "nx1");
      const int b1 = named("meshblock", "nx1") ? pin->GetInteger("meshblock", "nx1") : n1;
      if (n1 != b1 || named("mesh", "layer_f")) {
        Stop("mesh/x1_head_n: the head's cells are added to nx1 by default only with one "
             "MeshBlock along x1 and no mesh/layer_f.  Name mesh/nx1 with the head's "
             "cells in it, and mesh/x1_head_add = false");
      }
      pin->SetInteger("mesh", "nx1", n1 + nh);
      pin->SetInteger("meshblock", "nx1", n1 + nh);
      Log("<mesh>/nx1 = <meshblock>/nx1 = " + std::to_string(n1 + nh) + " (the deck's " +
          std::to_string(n1) + " + x1_head_n)");
    }
    pin->SetBoolean("mesh", "x1_head_add", false);   // (nx1 now holds them)
    if (!dnamed) {
      const Real dl = named("problem", "star_damp_d") ?
                      pin->GetReal("problem", "star_damp_d") : 1.5;
      const Real ld = named("problem", "star_damp_l") ?
                      pin->GetReal("problem", "star_damp_l") : 16.0;
      add("mesh", "x1_head_d", Num(dl*2.0*M_PI*x1min/(std::sqrt(ld*(ld + 1.0))*
                                                      std::sqrt(3.0))), why);
    }
    rin = x1min - pin->GetReal("mesh", "x1_head_d");
    if (pin->DoesBlockExist("hydro")) {
      add("problem", "star_damp_head", "true", why);
      if (named("hydro", "merge_lat_f")) {
        add("hydro", "merge_lat_rc", pin->GetString("mesh", "x1min"), why);
      }
    }
  }
  if (!named("rad_vet", "implicit_flux_x1min")) {
    add("rad_vet", "implicit_flux_x1min",
        Num(StarColumnFlux(pin->GetString("problem", "star_ic_file"), rin)), why);
  }
}
}  // namespace

void PgenEarlyDefaults(ParameterInput *pin) {
  if (!NewDefaults(pin)) return;
  auto named = [pin](const std::string &b, const std::string &k) {
    return pin->DoesParameterExist(b, k);
  };
  const std::string fb = pin->DoesBlockExist("mhd") ? "mhd" : "hydro";
  if (!pin->DoesBlockExist(fb)) return;
  const bool cs = named("mesh", "use_cubed_sphere") &&
                  pin->GetBoolean("mesh", "use_cubed_sphere");
  const bool sp = named("mesh", "use_spherical_polar") &&
                  pin->GetBoolean("mesh", "use_spherical_polar");
  if (!(cs || sp)) {
    if (!named(fb, "wellbalance_dynamic")) {
      Log("<" + fb + ">/wellbalance_dynamic = false (default skipped: not on the cubed "
          "sphere / spherical polar grid)");
    }
    return;
  }
  const std::string geo = cs ? "cs" : "sp";
  if (named(fb, "wellbalance_dynamic") && !pin->GetBoolean(fb, "wellbalance_dynamic")) {
    return;   // explicitly off: no WB defaults at all
  }
  for (const char *k : {"wellbalance_dynamic", "wb_x1"}) {
    if (named(fb, k)) continue;
    pin->GetOrAddBoolean(fb, k, true);
    Log("<" + fb + ">/" + k + " = true (default on a fresh " + geo + " star start)");
  }
  if (!named(fb, "wb_option")) {
    pin->GetOrAddString(fb, "wb_option", "polytropic");
    Log("<" + fb + ">/wb_option = polytropic (default with wellbalance_dynamic)");
  }
  // star_vet with <rad_vet> (a fresh start): the well-balanced radiative envelope, the
  // fine IC grid, the outflow top, the star's gravity and history, the steady start (to
  // 1e-8) on the balanced IC (newton), the radiation energy floor, the grid dump, the
  // imposed inner flux, floored cells keep their velocity and pay from their kinetic
  // energy
  if (!star_pgen || !pin->DoesBlockExist("rad_vet") || global_variable::restart_run) {
    return;
  }
  auto addw = [&](const std::string &b, const char *k, const std::string &v,
                  const std::string &why) {
    if (named(b, k)) return;
    pin->GetOrAddString(b, k, v);
    Log("<" + b + ">/" + k + " = " + v + why);
  };
  auto add = [&](const std::string &b, const char *k, const char *v) {
    addw(b, k, v, " (default on a fresh star start)");
  };
  StarLayerDefaults(pin, addw);
  add("rad_vet", "force_reference", "wb_level");
  add("problem", "star_nfine", "262144");
  add("problem", "star_bc_outer", "outflow");
  add("problem", "user_srcs", "true");
  add("problem", "user_hist", "true");
  add("rad_vet", "steady_init", "steady");
  add("rad_vet", "steady_tol", "1.0e-8");
  add("rad_vet", "e_floor", "1.0e-4");
  add("problem", "star_grid_dump", "true");
  add("problem", "star_ic_balance", "true");
  if (pin->GetBoolean("problem", "star_ic_balance")) {
    add("problem", "star_ic_balance_t", "newton");
  }
  if (sp) StarStartDefaults(pin, addw);
  if (named("rad_vet", "implicit_flux_x1min")) {
    add("rad_vet", "implicit_bc_x1min", "flux");
  }
  if (fb == "hydro") add("hydro", "dfloor_keep_velocity", "true");
  // floor_from_ekin where it is supported: general-EOS hydro without dual_energy
  if (fb == "hydro" && named("hydro", "eos") &&
      pin->GetString("hydro", "eos") == "general" &&
      !(named("hydro", "dual_energy") && pin->GetBoolean("hydro", "dual_energy"))) {
    add("hydro", "floor_from_ekin", "true");
  }
}

}  // namespace recipe
