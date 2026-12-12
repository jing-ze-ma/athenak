//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_params_matter.cpp
//! \brief keys of the matter side: opacities, scattering, coupling, floor caps, force
//! reference.

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <utility>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "units/units.hpp"
#include "rad_vet/rad_vet.hpp"
#include "utils/recipe.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ReadMatterKeys
//! \brief opacities, scattering, coupling to the gas, floor caps, force reference

void RadiationVet::ReadMatterKeys(ParameterInput *pin) {
  const bool nw = !global_variable::restart_run;
  // the fresh default of a scheme key, on a restart without it too (fix)
  auto fix = [&](const char *k, const char *v, const char *o) {
    return nw || recipe::Fix(pin, "rad_vet", k, v, o);
  };
  // opacities per unit mass (code units); kappa_e and kappa_f default to kappa_p
  {std::string op = pin->GetOrAddString("rad_vet","opacity",
      (nw && pin->DoesParameterExist("problem","star_opac_table")) ? "table" : "const");
  if (op.compare("const") == 0) {
    opacity_type = VET_OPAC_CONST;
  } else if (op.compare("powerlaw") == 0) {
    opacity_type = VET_OPAC_POWERLAW;
  } else if (op.compare("user") == 0) {
    opacity_type = VET_OPAC_USER;
  } else if (op.compare("table") == 0) {
    opacity_type = VET_OPAC_TABLE;
  } else {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet>/opacity = '" << op << "' is not a valid choice "
      << "(const | powerlaw | user | table)" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  }
  // table lookup units: T[K] = T_code*temp_unit_kelvin, rho_unit_cgs, kappa_unit
  otab.tunit = pin->GetOrAddReal("rad_vet","temp_unit_kelvin",1.0);
  otab.dunit = pin->GetOrAddReal("rad_vet","rho_unit_cgs",1.0);
  otab.kunit = pin->GetOrAddReal("rad_vet","kappa_unit",1.0);
  if (!(otab.tunit > 0.0) || !(otab.dunit > 0.0) || !(otab.kunit > 0.0)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet>/temp_unit_kelvin, rho_unit_cgs and kappa_unit must all "
      << "be positive" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  kappa_p = pin->GetOrAddReal("rad_vet","kappa_p",0.0);
  kappa_e = pin->GetOrAddReal("rad_vet","kappa_e",kappa_p);
  kappa_f = pin->GetOrAddReal("rad_vet","kappa_f",kappa_p);
  kappa_s = pin->GetOrAddReal("rad_vet","kappa_s",0.0);
  opac_rho_ref = pin->GetOrAddReal("rad_vet","rho_ref",1.0);
  opac_t_ref = pin->GetOrAddReal("rad_vet","t_ref",1.0);
  opac_a = pin->GetOrAddReal("rad_vet","opac_a",0.0);
  opac_b = pin->GetOrAddReal("rad_vet","opac_b",0.0);
  if (!(opac_rho_ref > 0.0) || !(opac_t_ref > 0.0)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet>/rho_ref and t_ref must be positive" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (kappa_p < 0.0 || kappa_e < 0.0 || kappa_f < 0.0 || kappa_s < 0.0) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet> opacities must be non-negative" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  opac_zero = (kappa_p == 0.0 && kappa_e == 0.0 && kappa_f == 0.0 && kappa_s == 0.0 &&
               opacity_type != VET_OPAC_USER && opacity_type != VET_OPAC_TABLE);
  // vet_scatter: electron scattering (on for a fresh run with rays and opacity = table).
  // Table split kappa_a = kappa_R - kappa_e >= vet_kappa_floor, kappa_e = vet_kappa_es
  // (const) or sigma_T x_e/(mu m_u) (eos); other laws: kappa_f, kappa_s. rho kappa_e goes
  // to opac(VET_OP_S), the extinction stays VET_OP_T; scattering exchanges no energy.
  // Closure source: VetScatterMix
  const bool fresh = !global_variable::restart_run;
  bool gen_eos_tab = false;   // <hydro|mhd>/eos = general with general_eos = table
  for (const char *bk : {"hydro", "mhd"}) {
    if (pin->DoesBlockExist(bk) && pin->DoesParameterExist(bk,"eos") &&
        pin->GetString(bk,"eos").compare("general") == 0 &&
        pin->DoesParameterExist(bk,"general_eos") &&
        pin->GetString(bk,"general_eos").compare("table") == 0) {
      gen_eos_tab = true;
    }
  }
  const bool vet_rays = !sph_geom || VetCurvedRays(pin);
  recipe::Old(pin, "rad_vet", "vet_scatter", "false");
  vscat = pin->GetOrAddBoolean("rad_vet","vet_scatter", fresh && vet_rays &&
                               opacity_type == VET_OPAC_TABLE);
  if (vscat) {
    std::string km = "const";
    if (opacity_type == VET_OPAC_TABLE) {
      // eos where a tabulated general EOS supplies x_e
      km = pin->GetOrAddString("rad_vet","vet_scatter_kappa_e",
          (gen_eos_tab && fix("vet_scatter_kappa_e", "eos", "const")) ? "eos" : "const");
      if (km.compare("const") == 0) {
        otab.scat = 1;
      } else if (km.compare("eos") == 0) {
        otab.scat = 2;
      } else {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "<rad_vet>/vet_scatter_kappa_e = '" << km << "' not "
          << "implemented (const | eos)" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      // cm^2/g -> code opacity per unit mass
      otab.kes = otab.kunit*pin->GetOrAddReal("rad_vet","vet_kappa_es",0.34);
      otab.kfl = otab.kunit*pin->GetOrAddReal("rad_vet","vet_kappa_floor",1.0e-5);
      // sigma_T/m_u [cm^2/g] (CODATA 2018)
      otab.kxe = otab.kunit*(6.6524587321e-25/1.66053906660e-24);
    }
    if (global_variable::my_rank == 0) {
      std::cout << "rad_vet: vet_scatter on, the ma form, J of the relaxed source";
      if (opacity_type == VET_OPAC_TABLE) {
        std::cout << ", table split kappa_e = " << km << " (kappa_e " << otab.kes
                  << ", floor " << otab.kfl << ", sigma_T/m_u " << otab.kxe
                  << ", code units)";
      } else {
        std::cout << ", kappa_e = kappa_s " << kappa_s;
      }
      std::cout << std::endl;
    }
  }

  // matter coupling: reads rho, v, gas energy from the fluid's conserved u0 and writes
  // u0(IEN), u0(IM1..3) back; needs <hydro> or <mhd> unless every opacity vanishes
  const bool have_mhd = pin->DoesBlockExist("mhd");
  bool have_hydro = pin->DoesBlockExist("hydro") || have_mhd;
  if (have_mhd && pin->DoesBlockExist("hydro")) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet> with both <hydro> and <mhd> (ion-neutral) is not "
      << "supported: the module couples to ONE fluid" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // <mhd> on the cubed sphere too (EmagBuild takes the C2P's orthonormal |B|^2)
  const std::string fblk = have_mhd ? "mhd" : "hydro";
  fl_on = have_hydro;
  fl_mhd = have_mhd;
  coupling = pin->GetOrAddBoolean("rad_vet","coupling",!opac_zero);
  gas_feedback = pin->GetOrAddBoolean("rad_vet","gas_feedback",true);
  // pdv_implicit = true (default): the gas pressure work, face flux p_f v_f, in the stage
  // solves at the pass iterate's T and v (PdvStage; order 2 where T is slaved by the
  // exchange), false: in the hydro's explicit stages.  Needs the gas coupling
  cln_pdv = pin->GetOrAddBoolean("rad_vet","pdv_implicit",true) && coupling &&
            gas_feedback && fl_on;
  // removed debug switches: only their production values
  {const std::pair<const char *, bool> rm[] = {{"opac_freeze", false},
       {"dbg_gas_heat", true}, {"dbg_gas_force", true},
       {"dbg_gas_force_trans", true}};
  for (const auto &r : rm) {
    if (pin->DoesParameterExist("rad_vet", r.first) &&
        pin->GetBoolean("rad_vet", r.first) != r.second) {
      std::cout << "### FATAL ERROR: <rad_vet>/" << r.first << " = "
                << pin->GetString("rad_vet", r.first) << " was removed (only "
                << (r.second ? "true" : "false") << ")" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }}
  if (coupling && !have_hydro) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet> matter coupling requires a <hydro> or <mhd> block"
      << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (!opac_zero && !coupling) {
    std::cout << "### WARNING: <rad_vet> has non-zero opacities but coupling = false: "
      << "the opacity enters the transport only" << std::endl;
  }
  // an isothermal gas has no energy equation to couple to
  if (have_hydro && (coupling || !opac_zero)) {
    std::string heos = pin->GetOrAddString(fblk,"eos","ideal");
    if (heos.compare("isothermal") == 0) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "<rad_vet> needs a hydro EOS with an energy equation, not "
        << "'isothermal'" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  // gas-only EOS
  if (have_hydro && pin->GetOrAddBoolean(fblk,"eos_radiation",false)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet> requires a GAS-ONLY EOS: <hydro>/eos_radiation must be "
      << "false (the radiation energy and pressure are evolved, not in the EOS)"
      << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // radiation constant in code units (equilibrium E = arad*T^4, T the EOS's code
  // temperature), required with emission/absorption
  if (coupling && (kappa_p > 0.0 || kappa_e > 0.0 ||
                   opacity_type == VET_OPAC_USER ||
                   opacity_type == VET_OPAC_TABLE)) {
    arad = pin->GetReal("rad_vet","arad");
    if (!(arad > 0.0)) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "<rad_vet>/arad must be positive" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  } else {
    arad = pin->GetOrAddReal("rad_vet","arad",0.0);
  }
  // floor-gas cap (read only when named)
  if (pin->DoesParameterExist("rad_vet","floorcap_rho")) {
    fcap_rho = pin->GetReal("rad_vet","floorcap_rho");
    if (pin->DoesParameterExist("rad_vet","floorcap_v")) {
      fcap_v = pin->GetReal("rad_vet","floorcap_v");
    }
    // floorcap_lz*: on; a restart file without the key keeps false
    auto lzd = [&](const char *k) {
      recipe::Old(pin, "rad_vet", k, "false");
      return nw || pin->DoesParameterExist("rad_vet", k);
    };
    // floorcap_lz: the velocity cap scales only the momentum off phi_hat (sp e3,
    // Cartesian (-y, x)/R, cs GnomonicPhiHat), the phi_hat part is kept: L_z exact
    fcap_lz = pin->GetOrAddBoolean("rad_vet","floorcap_lz",lzd("floorcap_lz"));
    if (fcap_lz && pmy_pack->pmesh->cart_str1) {   // (FloorCapMomentum: a uniform arm)
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<rad_vet>/floorcap_lz on a stretched Cartesian x1: "
                << "name floorcap_lz = false" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    // floorcap_lz_spin (default with floorcap_lz, needs it): the cap scales the whole
    // velocity, so |v| <= floorcap_v, and gives the L_z it removes to the gas at or
    // above floorcap_rho as one rigid rotation (FloorGasCap)
    fcap_spin = pin->GetOrAddBoolean("rad_vet","floorcap_lz_spin",
                                     lzd("floorcap_lz_spin") && fcap_lz);
    // floorcap_report N (read when named): the counters every N cycles
    fcap_report = pin->DoesParameterExist("rad_vet","floorcap_report") ?
                  pin->GetInteger("rad_vet","floorcap_report") : 25;
    if (fcap_spin && !fcap_lz) {
      std::cout << "### FATAL ERROR: <rad_vet>/floorcap_lz_spin needs floorcap_lz"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (fcap_rho > 0.0 && (!coupling || !(arad > 0.0))) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<rad_vet>/floorcap_rho needs coupling and arad > 0"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }
    Kokkos::realloc(fcap_cnt, 6);
    if (global_variable::my_rank == 0 && fcap_rho > 0.0) {
      std::cout << "<rad_vet> floorcap: rho < " << fcap_rho << ": |v| <= " << fcap_v
                << " (0 = no cap), T <= T_rad, clipped KE -> E_rad" << std::endl;
    }
  }
  // unit audit: print each code-unit constant next to the value <units> implies and warn
  // on a mismatch (diagnostic; the inputs are used unchanged)
  if (pmy_pack->punit != nullptr && global_variable::my_rank == 0) {
    const auto *pu = pmy_pack->punit;
    std::string eblk = pin->DoesBlockExist("mhd") ? "mhd" : "hydro";
    // only the general EOS table works at mu_ref = 1 (EOS_Data::temp_cgs)
    const bool tab = pin->DoesParameterExist(eblk, "eos") &&
                     (pin->GetString(eblk, "eos").compare("general") == 0) &&
                     (pin->GetOrAddString(eblk, "general_eos", "gamma") == "table");
    const Real tu = pu->temperature_cgs()/(tab ? pu->mu() : 1.0);
    const Real cexp = units::Units::speed_of_light_cgs/pu->velocity_cgs();
    const Real aexp = units::Units::rad_constant_cgs*SQR(SQR(tu))/pu->pressure_cgs();
    const Real dexp = pu->density_cgs();
    const Real kexp = pu->density_cgs()*pu->length_cgs();
    auto line = [](const char *key, Real val, Real ex, const char *unit) {
      const Real rel = std::abs(val/ex - 1.0);
      std::cout << "<rad_vet>/" << key << " = " << val << " [code] ; <units> implies "
                << ex << " (" << unit << "), rel. diff " << rel
                << (rel > 1.0e-5 ? "  <-- WARNING: inconsistent with <units>" : "")
                << std::endl;
    };
    line("c_light", c_light, cexp, "c in code velocity");
    if (arad > 0.0) line("arad", arad, aexp, "a_rad T_unit^4 / p_unit");
    line("temp_unit_kelvin", otab.tunit, tu, "K per code temperature");
    line("rho_unit_cgs", otab.dunit, dexp, "g/cm^3 per code density");
    line("kappa_unit", otab.kunit, kexp, "code opacity per cm^2/g");
  }

  // force_reference: wb_arad = an external well-balanced scheme delivers rho*arad_ref to
  // the gas (SetForceReference, required); clean = the solve's own force of its first
  // coupled solve, the hydro's static well-balanced background
  {std::string fr = pin->GetOrAddString("rad_vet","force_reference","none");
  if (fr.compare("none") == 0) {
    force_ref = VET_FREF_NONE;
  } else if (fr.compare("wb_arad") == 0) {
    force_ref = VET_FREF_WB_ARAD;
  } else if (fr.compare("clean") == 0) {
    force_ref = VET_FREF_CLEAN;
  } else if (fr.compare("wb_arad_md") == 0) {   // (a restart stores its key: named)
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet>/force_reference = wb_arad_md is removed: set wb_level "
      << "(on a restart: rad_vet/force_reference=wb_level on the command line)"
      << std::endl;
    std::exit(EXIT_FAILURE);
  } else if (fr.compare("wb_level") == 0) {   // wb_arad on Phi's level sets
    force_ref = VET_FREF_WB_ARAD;
    fref_lvl = true;
    const auto &ms = pmy_pack->pmesh->mesh_indcs;
    fref_lvl_nb = pin->GetOrAddInteger("rad_vet", "wb_level_nbin",
        (pmy_pack->pmesh->use_spherical_polar || ms.nx1 < 2) ? ms.nx1 : ms.nx1/2);
  } else {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet>/force_reference = '" << fr << "' is not a valid choice "
      << "(none | wb_arad | wb_level | clean)"
      << std::endl;
    std::exit(EXIT_FAILURE);
  }
  }
  // force_reference_work (wb_arad): auto = split when the pgen gives the gas the
  // reference work (fref_wsplit_ok before SetForceReference), else full
  fref_wsplit = false;
  fref_wsplit_auto = false;
  const bool fwb = (force_ref == VET_FREF_WB_ARAD);
  if (fwb || pin->DoesParameterExist("rad_vet", "force_reference_work")) {
    const std::string fw = pin->GetOrAddString("rad_vet", "force_reference_work",
                                               "auto");
    // (auto only; a named split is auto that must resolve to split, SetForceReference)
    if (fw.compare("split") != 0 && fw.compare("auto") != 0) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "<rad_vet>/force_reference_work = '" << fw << "' was removed: "
        << "C runs auto (split where the pgen gives the reference work)" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    fref_wsplit = fwb;
    fref_wsplit_auto = fref_wsplit;
    fref_wnsplit = (fw.compare("split") == 0);
    // (split is auto that must resolve to split: the line runs as auto, no restart
    // fallback)
    if (fref_wnsplit) pin->SetString("rad_vet", "force_reference_work", "auto");
  }
  // the split work's stiff form (force_reference_work_stiff)
  fref_wstiff = fref_wsplit;
  // the hydro integrator's stage weights (driver.cpp), for fref_wacc
  {
    const std::string hi = pin->DoesParameterExist("time", "integrator") ?
                           pin->GetString("time", "integrator") : "rk2";
    fref_hnst = 0;
    if (hi.compare("rk1") == 0) {
      fref_hnst = 1;
      fref_hgam0[0] = 0.0;  fref_hbeta[0] = 1.0;
    } else if (hi.compare("rk2") == 0) {
      fref_hnst = 2;
      fref_hgam0[0] = 0.0;  fref_hbeta[0] = 1.0;
      fref_hgam0[1] = 0.5;  fref_hbeta[1] = 0.5;
    } else if (hi.compare("rk3") == 0) {
      fref_hnst = 3;
      fref_hgam0[0] = 0.0;      fref_hbeta[0] = 1.0;
      fref_hgam0[1] = 0.25;     fref_hbeta[1] = 0.25;
      fref_hgam0[2] = 2.0/3.0;  fref_hbeta[2] = 2.0/3.0;
    }
  }
  if (force_ref != VET_FREF_NONE && !(coupling && gas_feedback)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet>/force_reference needs coupling = true and "
      << "gas_feedback = true: it modifies the momentum handed to the gas" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  const bool crv = pmy_pack->pmesh->use_spherical_polar ||
                   pmy_pack->pmesh->use_cubed_sphere;
  if (cln_lzstar && !(crv && gas_feedback)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet>/lz_return = star needs a spherical-polar or cubed-sphere "
      << "mesh and gas_feedback = true: the gas takes the L_z" << std::endl;
    std::exit(EXIT_FAILURE);
  }
}

}  // namespace radvet
