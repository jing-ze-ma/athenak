//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_params_closure.cpp
//! \brief keys of the closure: rays, rotation, boundary emission.
//!
//!  called from: rad_vet.cpp, rad_vet_closure_faces.cpp, rays/sc_cart_setup.cpp,
//!    rays/sc_cs_sweep.cpp, rays/sc_sph_sweep.cpp
//!  calls into: rays/sc_directions.cpp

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
#include "utils/recipe.hpp"

namespace radvet {

extern bool g_vra_adv;   // vet_rotate_advance (rays/sc_directions.cpp)

//----------------------------------------------------------------------------------------
//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VetBcInit
//! \brief x1 boundary intensity of the formal solutions, one rule for vet_sc and vet_gd.
//!   vet_bc_inner = auto | diff | emit (alias vet_gd_inner): rays entering at a Marshak
//!     or flux inner face; diff = the bottom cell's diffusion intensity (vet_bc_diff),
//!     emit = the face's own emission (bath implicit_ebath_x1min, or black sphere 4 F/c),
//!     auto = emit at Marshak, diff at flux. Restart files without it: vet_sc auto if
//!     vet_bc_bath, else diff; vet_gd diff.
//!   vet_bc_reflect = auto | mirror | open at a reflecting x1 end: mirror = specular
//!     (H = 0 at the face); open = diffusion at x1min, vacuum at x1max; auto = diffusion
//!     at x1min, mirror at x1max on vet_sc. vet_gd cannot mirror (its global set has no
//!     specular images). Restart files without it: open.

void RadiationVet::VetBcInit(ParameterInput *pin, const bool gd) {
  const bool rst = global_variable::restart_run;
  const std::string kin = gd ? VetKeyName(pin, "vet_bc_inner", {"vet_gd_inner"})
                             : std::string("vet_bc_inner");
  const bool bnamed = pin->DoesParameterExist("rad_vet", "vet_bc_bath");
  const bool bath = bnamed ? pin->GetBoolean("rad_vet", "vet_bc_bath") : !rst;
  std::string vi;
  if (pin->DoesParameterExist("rad_vet", kin)) {
    vi = pin->GetString("rad_vet", kin);
  } else if (!gd && (rst || (bnamed && !bath))) {
    vi = bath ? "auto" : "diff";     // vet_sc: the vet_bc_bath rule
  } else if (gd && rst) {
    vi = "diff";                     // vet_gd: vet_gd_inner unset
  } else {
    vi = pin->GetOrAddString("rad_vet", "vet_bc_inner", "auto");
  }
  if (vi.compare("diff") == 0) {
    vet_bc_inner = 0;
  } else if (vi.compare("emit") == 0) {
    vet_bc_inner = 1;
  } else if (vi.compare("auto") == 0) {
    vet_bc_inner = 2;
  } else {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<rad_vet>/" << kin << " = '" << vi << "' is not a choice "
              << "(auto | diff | emit)" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  std::string vr;
  if (pin->DoesParameterExist("rad_vet", "vet_bc_reflect")) {
    vr = pin->GetString("rad_vet", "vet_bc_reflect");
  } else if (rst) {
    vr = "open";
  } else {
    vr = pin->GetOrAddString("rad_vet", "vet_bc_reflect", "auto");
  }
  if (vr.compare("auto") == 0) {
    // inner end: diffusion intensity (the isotropic part of H = 0); outer end: mirror
    vet_bc_mirror = false;
    vet_bc_mirror_hi = !gd;
  } else if (vr.compare("mirror") == 0) {
    if (gd) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<rad_vet>/vet_bc_reflect = mirror is not available on "
                << "vet_gd (its direction set is global: the specular image of a "
                << "direction is not in it); use auto or open" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    vet_bc_mirror = true;
    vet_bc_mirror_hi = true;
  } else if (vr.compare("open") == 0) {
    vet_bc_mirror = false;
    vet_bc_mirror_hi = false;
  } else {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<rad_vet>/vet_bc_reflect = '" << vr << "' is not a choice "
              << "(auto | mirror | open)" << std::endl;
    std::exit(EXIT_FAILURE);
  }
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::VetBcEmit
//! \brief vet_bc_inner resolves to emit at the current inner x1 face

bool RadiationVet::VetBcEmit() const {
  if (ibc_x1min == VET_IBC_OUTFLOW) {return true;}   // clean: nothing enters
  if (vet_bc_inner == 1) {
    return (ibc_x1min == VET_IBC_MARSHAK) || (ibc_x1min == VET_IBC_FLUX);
  }
  if (vet_bc_inner == 2) {return (ibc_x1min == VET_IBC_MARSHAK);}
  return false;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RotAvgParse
//! \brief <rad_vet>/vet_rotate_avg (+ _weight) and vet_rotate_avg_ema*, after the
//! closure's rotation keys

void RadiationVet::RotAvgParse(ParameterInput *pin) {
  // vet_rotate_avg = K (read only when named; < 2 off): closure averaged over the last
  // K rotated sets (the ring, rad_vet_closure_ring.cpp)
  if (pin->DoesParameterExist("rad_vet","vet_rotate_avg")) {
    vra_k = pin->GetInteger("rad_vet","vet_rotate_avg");
    if (vra_k > VET_RA_NF) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<rad_vet>/vet_rotate_avg must be <= " << VET_RA_NF
                << std::endl;
      std::exit(EXIT_FAILURE);
    }
    vra_on = (vra_k >= 2) && (vgd_on || vet_sc);
    const bool rot = vgd_on ? ScRotOn() : vsc_rot;
    if (vra_on && !rot && global_variable::my_rank == 0) {
      std::cout << "<rad_vet> vet_rotate_avg = " << vra_k << ": the direction set does "
                << "not rotate (vet_gd_rotate_dt / _every 0, or pinned): inert"
                << std::endl;
    }
    if (vra_on && rot && global_variable::my_rank == 0) {
      std::cout << "<rad_vet> vet_rotate_avg = " << vra_k << ": the "
                << (vgd_on ? "vet_gd" : "vet_sc") << " closure is the mean over the "
                << "last " << vra_k << " rotated sets" << std::endl;
    }
  }
  // vet_rotate_avg_ema = N (default 128 for a fresh run whose set rotates; 0 off): the
  // exponential moving average over the rotated sets
  const bool nw = !global_variable::restart_run;
  const bool erot = nw && (vgd_on || vet_sc) && (vgd_on ? ScRotOn() : vsc_rot);
  recipe::Old(pin, "rad_vet", "vet_rotate_avg_ema", "0");
  if (erot || pin->DoesParameterExist("rad_vet","vet_rotate_avg_ema")) {
    vra_ema_n = pin->GetOrAddReal("rad_vet","vet_rotate_avg_ema",128.0);
  }
  if (vra_ema_n >= 1.0 && (vgd_on || vet_sc)) {
    vra_ema = true;
    vra_k = 3;   // slot 0 the EMA, slot 1 the change-test aux, slot 2 the Delta
    {
      // vet_rotate_avg_ema_change_form = linear | step
      const std::string fm = pin->GetOrAddString("rad_vet",
                                                 "vet_rotate_avg_ema_change_form",
                                                 "linear");
      if (fm.compare("step") == 0) {
        vra_ema_chstep = true;
      } else if (fm.compare("linear") != 0) {
        std::cout << "### FATAL ERROR <rad_vet>/vet_rotate_avg_ema_change_form = '" << fm
                  << "' is not a choice (linear | step)" << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }
    vra_ema_wb = vgd_on;
    recipe::Rule(pin, "rad_vet", "vet_rotate_avg_ema_wb", vgd_on ? "true" : "false");
    vra_on = true;
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> vet_rotate_avg_ema = " << vra_ema_n << ": "
                << "the closure is an exponential moving average over the rotated sets "
                << "(a = 1/N per block; change test eps " << kEmaEps << ")"
                << "; vet_rotate_avg is not used"
                << std::endl;
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ReadClosureKeys
//! \brief the closure: rays, rotation, boundary emission

void RadiationVet::ReadClosureKeys(ParameterInput *pin) {
  const bool nw = !global_variable::restart_run;
  // the fresh default of a scheme key, on a restart without it too (fix)
  auto fix = [&](const char *k, const char *v, const char *o) {
    return nw || recipe::Fix(pin, "rad_vet", k, v, o);
  };
  MeshBlockPack *ppack = pmy_pack;
  const bool fresh = !global_variable::restart_run;
  // closure
  vet_sc = false;
  vet_full = false;
  vet_ncall = 0.0;
  vray_ready = false;
  // sc: short characteristics, on a Cartesian mesh and (vgd_on) on spherical polar and
  // the cubed sphere.  An older name is read as sc only where it ran the same closure:
  // vet_sc on a Cartesian mesh, vet_col with vet_gd = true on a curved one; with an
  // analytic closure_form there also vet_col and, in a restart file, m1, minerbo, kershaw
  // and eddington (a file without the key ran m1)
  {std::string cl = pin->GetOrAddString("rad_vet","closure",
                                        global_variable::restart_run ? "m1" : "sc");
  if (cl.compare("sc") != 0) {
    const bool an = sph_geom && VetAnalytic(pin);
    const bool gd = sph_geom && pin->DoesParameterExist("rad_vet","vet_gd") &&
                    pin->GetBoolean("rad_vet","vet_gd");
    const bool oldcl = (cl.compare("m1") == 0) || (cl.compare("minerbo") == 0) ||
                       (cl.compare("kershaw") == 0) || (cl.compare("eddington") == 0);
    if (!((cl.compare("vet_sc") == 0 && !sph_geom) ||
          (cl.compare("vet_col") == 0 && (gd || an)) ||
          (oldcl && an && global_variable::restart_run))) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "<rad_vet>/closure = '" << cl << "' was removed (only sc: the "
        << "rays, on every mesh; vet_sc is read as sc on a Cartesian mesh, vet_col with "
        << "vet_gd = true on spherical polar and the cubed sphere; the analytic closures "
        << "are closure_form = eddington | sphere).  Name closure = sc to change to the "
        << "rays" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (global_variable::my_rank == 0) {
      std::cout << "### NOTE: <rad_vet>/closure = " << cl << " is read as sc (the same "
                << "closure under its new name)" << std::endl;
    }
    pin->SetString("rad_vet","closure","sc");
  }
  // vet_source_noesrc (default false on every mesh): the rays' source without the
  // explicit source term in backward-Euler solves (VsrcNoes; rays/sc_source.cpp)
  vsrc_noes = pin->GetOrAddBoolean("rad_vet","vet_source_noesrc",false);
  // csc (FELIM3 C1, read only when named): the intensities of a fixed set are the state
  // (rays/sc_csc.cpp); csc_reach: extra width of its loss-table search (beyond the reach)
  csc_on = pin->DoesParameterExist("rad_vet","csc") && pin->GetBoolean("rad_vet","csc");
  // hrflux (read only when named; tdholo/proto/qd.py): the moments stay the state (E,
  // cell F), their face fluxes take the half ranges of csc rays swept as a
  // time-dependent closure, twice per step (not state, re-anchored to E)
  csc_hr = pin->DoesParameterExist("rad_vet","hrflux") &&
           pin->GetBoolean("rad_vet","hrflux");
  // hrflux_rays = gd (default, USER 12-06) | csc: the shapes from the gd sweep (steady, no ray
  // state) or from the csc rays
  hr_gd = csc_hr && (!pin->DoesParameterExist("rad_vet","hrflux_rays") ||
                    pin->GetString("rad_vet","hrflux_rays") == "gd");   // (default gd)
  // hrflux_gd_extrap (hrflux_rays = gd; default true, USER 12-06; false: every stage re-traces):
  // the gd rays hold no state, so the closure takes the trunk's closure_form = extrap1
  // (one sweep per step).  closure_form = eddington | sphere: no rays, the faces take the
  // analytic closure's half ranges as gd's (HrShapes), built once per step as the trunk's
  // (neither key read: a named one is never read)
  const bool anl = cln_edd || cln_sphere;
  hr_gdx = hr_gd && (anl || !pin->DoesParameterExist("rad_vet","hrflux_gd_extrap") ||
                     pin->GetBoolean("rad_vet","hrflux_gd_extrap"));
  if (csc_hr && anl && !hr_gd) {   // (csc rays are the closure's state)
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<rad_vet>/hrflux_rays = csc needs closure_form = extrap1" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // hrflux_gd_consistency (gd; default true, USER 12-06; the absorbing shadow holds with
  // the strict pass 0): the faces' half
  // ranges tilted to the rays' face flux as the trunk's closure consistency (FaceBracket's
  // face_thin), so E = J of the rays carries the sweep's face flux
  hr_gdc = hr_gd && !anl && (!pin->DoesParameterExist("rad_vet","hrflux_gd_consistency") ||
                     pin->GetBoolean("rad_vet","hrflux_gd_consistency"));
  // (gd on the cubed sphere: L_z is the cell F rows' lever form, HrCellFlux, as csc's;
  // lz_telescope reads face momenta hrflux has not: wb_cs 0.17 c_s with it)
  if (hr_gd && pmy_pack->pmesh->use_cubed_sphere && cln_lzt) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<rad_vet>/hrflux on the cubed sphere with lz_telescope: name "
              << "rad_vet/lz_telescope = false" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  hr_td = hr_gd && pin->DoesParameterExist("rad_vet","hrflux_rays_td") &&
          pin->GetBoolean("rad_vet","hrflux_rays_td");
  // (closure_form = eddington | sphere: no rays, so no ray state: the keys are read and
  // have no effect, a named NOTE, as vet_gd_rotate_every on a Cartesian mesh)
  if (hr_td && anl) {
    for (const char *k : {"hrflux_rays_td_bdf2", "hrflux_rays_td_init",
                          "hrflux_rays_td_sdirk2"}) {
      if (pin->DoesParameterExist("rad_vet",k)) pin->GetString("rad_vet",k);
    }
    if (global_variable::my_rank == 0) {
      std::cout << "### NOTE: <rad_vet>/hrflux_rays_td has no effect with closure_form = "
                << "eddington | sphere (no rays)" << std::endl;
    }
    hr_td = false;
  }
  // hrflux_rays_td_bdf2 (read only when named; false): BDF2 rays.  hrflux_rays_td_sdirk2
  // (read only when named; default true unless BDF2, USER 12-07): the rays take the
  // moments' SDIRK2 stages (ClosureIterate's stage 1, HrTdAccept's stage 2); under
  // time_scheme = be backward-Euler rays (HrTdInit)
  hr_tdb = hr_td && pin->DoesParameterExist("rad_vet","hrflux_rays_td_bdf2") &&
           pin->GetBoolean("rad_vet","hrflux_rays_td_bdf2");
  hr_tds2n = pin->DoesParameterExist("rad_vet","hrflux_rays_td_sdirk2");
  hr_tds2 = hr_td && (hr_tds2n ? pin->GetBoolean("rad_vet","hrflux_rays_td_sdirk2") : !hr_tdb);
  if (hr_tds2 && hr_tdb) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<rad_vet>/hrflux_rays_td_sdirk2 and hrflux_rays_td_bdf2: one ray scheme"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // hrflux_rays_td_bdf2_ratio: the largest dt_n/dt_{n-1} of a BDF2 ray step (zero
  // stability: < 1 + sqrt 2; read only when named, 2); above it the rays take backward Euler (named NOTE)
  if (pin->DoesParameterExist("rad_vet","hrflux_rays_td_bdf2_ratio")) {
    hr_tdom = pin->GetReal("rad_vet","hrflux_rays_td_bdf2_ratio");
  }
  if (hr_tdb && !(hr_tdom > 0.0 && hr_tdom < 1.0 + std::sqrt(2.0))) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<rad_vet>/hrflux_rays_td_bdf2_ratio must be in (0, 1 + sqrt 2)" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // hrflux_rays_td_init (read only when named): static (default, I^0 the first build's
  // steady sweep) | local (I^0_d = the cell's E, isotropic: a vacuum starts empty)
  hr_tdin = hr_td && pin->DoesParameterExist("rad_vet","hrflux_rays_td_init");
  hr_tdi = hr_tdin && pin->GetString("rad_vet","hrflux_rays_td_init") == "local";
  if (hr_td && !hr_gdx) {   // (one build per accepted step, the arena over vgd_i)
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<rad_vet>/hrflux_rays_td needs the gd rays' closure (closure_form = "
              << "extrap1, hrflux_gd_extrap = true)" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  csc_on = csc_on || (csc_hr && !hr_gd);
  // hrflux_kappa_max (read only when named): the closure rays' outflow kappa in [1, it]
  // (1: the step form; 2-D: step, as qd.py's, until the 2nd order is positive there)
  if (csc_hr && pin->DoesParameterExist("rad_vet","hrflux_kappa_max")) {
    csc_hrk = pin->GetReal("rad_vet","hrflux_kappa_max");
  }
  // hrflux_face_f (hrflux; default true, USER 12-06; TDHOLO6 c3, tdholo/HANDBACK6.md
  // ROUND 2): the face energy flux is the staggered momentum F_f (HrFaceF), its (1 - w)
  // share the telegraph with an implicit upwind memory F_v^n
  hr_ff = csc_hr && (!pin->DoesParameterExist("rad_vet","hrflux_face_f") ||
                     pin->GetBoolean("rad_vet","hrflux_face_f"));
  // hrflux_telegraph (default true under hrflux_rays = gd, USER 12-06): face_f's telegraph
  // (1 - w) share with its memory F_v^n, the momentum staying the rows' cell F (gd: steady
  // c/chi lost order_time)
  hr_tg = hr_ff || (csc_hr && (pin->DoesParameterExist("rad_vet","hrflux_telegraph") ?
                               pin->GetBoolean("rad_vet","hrflux_telegraph") : hr_gd));
  // hrflux_trunk_telegraph (default true under hrflux_rays = gd, USER 12-06; needs the
  // telegraph): the trunk's form of
  // its (1 - w) share: w = S(ThinG) also on thin faces (an isotropic thin field is not
  // streaming), memory F_v^n = the face flux that moved E (the trunk's G = f0), F_v^0 the
  // cells' mean (InitFaceFluxes); order_space
  hr_tt = csc_hr && (pin->DoesParameterExist("rad_vet","hrflux_trunk_telegraph") ?
                    pin->GetBoolean("rad_vet","hrflux_trunk_telegraph") : hr_gd && hr_tg);
  if (hr_tt && !hr_tg) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<rad_vet>/hrflux_trunk_telegraph needs the telegraph (hrflux_telegraph"
              << " or hrflux_face_f): the steady c/chi is unbounded on thin faces"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // hrflux_pi_tau (hrflux; default true, USER 12-07): HrPi's (1 - w) D E at the face linear
  // in optical depth (the trunk's HcTauW), not the cells' mean: a 2:1 radial cell jump
  hr_pt = csc_hr && (!pin->DoesParameterExist("rad_vet","hrflux_pi_tau") ||
                     pin->GetBoolean("rad_vet","hrflux_pi_tau"));
  // hrflux_expo (opt-in, read when named; LITAPPLY): the telegraph faces' exact
  // exponential factors over h (Stone, Mihalas & Norman 1992 eq. 26), HrTh
  hr_ex = pin->DoesParameterExist("rad_vet","hrflux_expo") &&
          pin->GetBoolean("rad_vet","hrflux_expo");
  if (hr_ex && !hr_tg) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<rad_vet>/hrflux_expo needs hrflux with its telegraph" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (pin->DoesParameterExist("rad_vet","hrflux_ray_drag")) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<rad_vet>/hrflux_ray_drag retired (USER 12-06): c3 uses the rows' force"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // (hrflux, csc or gd rays: no face F solve, so none of its fwb / flux_cone / fwork; a
  // restart file of the trunk stores them on)
  if (csc_hr && (cln_fwb || cln_fcone || cln_fwork)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<rad_vet>/hrflux without the F solve's fwb, flux_cone, fwork: name "
              << "closure_consistency = false, flux_cone = false, lz_spin = false"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  cln_extrap = cln_extrap && (!csc_hr || hr_gdx);   // (its own closure form: one sweep per step)
  // hrflux_sweeps (hrflux; default 1): 2 = the step's rays from a last sweep of the new
  // state (HrSweep), 1 = the re-solve's rays are the step's (TDHOLO5 qds.py)
  if (csc_hr) {hr_nsw = 1;}
  if (csc_hr && pin->DoesParameterExist("rad_vet","hrflux_sweeps")) {
    hr_nsw = pin->GetInteger("rad_vet","hrflux_sweeps");
    if (hr_nsw != 1 && hr_nsw != 2) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
                << "<rad_vet>/hrflux_sweeps must be 1 or 2" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  // hrflux_table_mb (hrflux; default 1024): the readers' pair table hr_c per rank in MB,
  // shells taken in chunks that fit (bitwise for any value); also the csc sub-ray feet's
  // (CscFeet: all held, else a window of shells)
  if (csc_hr && pin->DoesParameterExist("rad_vet","hrflux_table_mb")) {
    hr_tmb = pin->GetReal("rad_vet","hrflux_table_mb");
  }
  // csc_split_spread (0 off = 8 x 8, 2..8; default 4 under hrflux, else off): a cell whose
  // corners reach two upwind shells takes sub-rays from its corners' spread, at least
  // this many per side (CscVisit), not 8 x 8
  csc_sx = (csc_on && csc_hr) ? 4 : 0;
  if (csc_on && pin->DoesParameterExist("rad_vet","csc_split_spread")) {
    csc_sx = pin->GetInteger("rad_vet","csc_split_spread");
  }
  if (csc_sx != 0 && (csc_sx < 2 || csc_sx > 8)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<rad_vet>/csc_split_spread = " << csc_sx << " is not 0 (off) or 2..8"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // hrflux_pc_columns (hrflux; default true, USER 12-06): the x1 lines of the
  // preconditioner also take the lateral streaming's donors in the cell's column and
  // lateral neighbours (sph)
  hr_pcc = csc_hr && !hr_gd && (!pin->DoesParameterExist("rad_vet","hrflux_pc_columns") ||
           pin->GetBoolean("rad_vet","hrflux_pc_columns"));
  // hrflux_budget (hrflux; default true, USER 12-06): the gas-coupled Newton passes take
  // the budget norm and the Eisenstat-Walker linear tolerance as the trunk's (PassSetup);
  // false: the strict test
  hr_bud = csc_hr && (!pin->DoesParameterExist("rad_vet","hrflux_budget") ||
                      pin->GetBoolean("rad_vet","hrflux_budget"));
  // hrflux_pass0_budget (read only when named): pass 0 without a closure pass in the
  // trunk's closure-pass norm (newton_closure_budget: budget, 0.1 newton_conv_max), not strict
  hr_p0b = csc_hr && pin->DoesParameterExist("rad_vet","hrflux_pass0_budget") &&
           pin->GetBoolean("rad_vet","hrflux_pass0_budget");
  // hrflux_pass_contract (read only when named; default on with hrflux_rays_td): the
  // budget passes also stop when the remaining correction their contraction predicts is
  // below the time-error tolerance
  hr_pct = csc_hr && (pin->DoesParameterExist("rad_vet","hrflux_pass_contract") ?
                      pin->GetBoolean("rad_vet","hrflux_pass_contract") : hr_td);
  // csc_emit (C3, read only when named): emission at T^{n+1} in the thin zone
  csc_em = csc_on && pin->DoesParameterExist("rad_vet","csc_emit") &&
           pin->GetBoolean("rad_vet","csc_emit");
  // C4 (read only when named): the max-entropy |f| cap; the round-trip gate's cycle
  if (pin->DoesParameterExist("rad_vet","csc_rz_fmax")) {
    csc_rzfmax = pin->GetReal("rad_vet","csc_rz_fmax");
  }
  if (pin->DoesParameterExist("rad_vet","csc_rz_flip")) {
    csc_rzflip = pin->GetInteger("rad_vet","csc_rz_flip");
  }
  if (pin->DoesParameterExist("rad_vet","csc_rz_test")) {
    csc_rztest = pin->GetInteger("rad_vet","csc_rz_test");
  }
  if (pin->DoesParameterExist("rad_vet","csc_reach")) {
    csc_reach = pin->GetInteger("rad_vet","csc_reach");
  }
  // csc_xr: the footprints' reach beyond the 2 x 2 read box (widens the ray halo)
  if (csc_on) {
    vgd_xr = pin->DoesParameterExist("rad_vet","csc_xr") ?
             pin->GetInteger("rad_vet","csc_xr") : 2;
  }
  // csc_zones (FELIM3 C2, read only when named; needs csc): DOM and MOM zones
  // (solve/rad_vet_cscz.cpp); csc_tau_s: the DOM zone's largest tau_c = chi_T V/A_x1
  cscz_on = csc_on && pin->DoesParameterExist("rad_vet","csc_zones") &&
            pin->GetBoolean("rad_vet","csc_zones");
  // csc_dom_gas (read only when named, default false): the DOM gas takes the collision
  // exchange (else frozen, booked, until C3's implicit correction)
  if (cscz_on) {
    cscz_taus = pin->GetOrAddReal("rad_vet","csc_tau_s",1.0);
    cscz_gas = pin->DoesParameterExist("rad_vet","csc_dom_gas") &&
               pin->GetBoolean("rad_vet","csc_dom_gas");
    // (csc_emit, C3: the DOM emission at T^{n+1} is C1's, not part of csc_sr)
    cscz_emit = pin->DoesParameterExist("rad_vet","csc_emit") &&
                pin->GetBoolean("rad_vet","csc_emit");
    // (csc_steady_sweeps: the DOM sweeps of a steady_init pass)
    cscz_ssw = pin->GetOrAddInteger("rad_vet","csc_steady_sweeps",1);
    // (csc_steady_tol, 0 off: steady_init also needs the DOM zone's own change below it;
    // USER 12-04: 1e-8 by default with csc_dom_gas, whose force reference needs a filled DOM)
    cscz_ztol = pin->GetOrAddReal("rad_vet","csc_steady_tol",cscz_gas ? 1.0e-8 : 0.0);
    // (csc_rezone, C4: the zones move with the field, solve/rad_vet_cscz.cpp)
    cscz_rz = pin->DoesParameterExist("rad_vet","csc_rezone") &&
              pin->GetBoolean("rad_vet","csc_rezone");
    const char *rk[7] = {"csc_rz_f_lo", "csc_rz_f_hi", "csc_rz_d_lo", "csc_rz_d_hi",
                         "csc_rz_dwell", "csc_rz_every", "csc_rz_tau_max"};
    for (int q = 0; q < 7 && cscz_rz; ++q) {
      cscz_rzk[q] = pin->GetOrAddReal("rad_vet", rk[q], cscz_rzk[q]);
    }
  }
  if (!sph_geom) {
    // a Cartesian mesh (the slab, rays/sc_cart_setup.cpp)
    vet_sc = true;
    VetRotInit(pin);   // the vet_gd rotation keys and defaults
    // vet_gd_rotate_every has no vet_sc clock: inert
    if (pin->DoesParameterExist("rad_vet","vet_gd_rotate_every") &&
        pin->GetInteger("rad_vet","vet_gd_rotate_every") > 0 &&
        global_variable::my_rank == 0) {
      std::cout << "### NOTE: <rad_vet>/vet_gd_rotate_every has no effect on a "
                << "Cartesian mesh (the set does not rotate); name vet_gd_rotate_dt"
                << std::endl;
    }
    RotAvgParse(pin);  // vet_rotate_avg (shared key)
    // a set rotating in time: the ring, live with the cross-fade, as on spherical polar
    // and the cubed sphere (the old vet_sc moment averaging and the slope correction of
    // a rotating set without the ring were removed: ring = off is refused, a restart file
    // without the key continues on the ring)
    if (vsc_rot && ScRotOn()) {
      if (cln_ring_named && cln_ring == 0) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "<rad_vet>/ring = off with a rotating Cartesian set: the "
          << "moment averaging and the slope correction of the old Cartesian sweep were "
          << "removed; name ring = live (or jump), or a fixed set (vet_gd_rotate_dt = 0)"
          << std::endl;
        std::exit(EXIT_FAILURE);
      }
      if (!cln_ring_named) {
        cln_ring = 1;
        if (vra_on) g_vra_adv = true;   // (VetRotInit: the averaged window advances on the ring)
        pin->SetString("rad_vet", "ring", "live");
        if (global_variable::restart_run && global_variable::my_rank == 0) {
          std::cout << "### NOTE: <rad_vet>/ring = live: the restart file's rotating "
                    << "Cartesian set continues on the ring (the old moment averaging "
                    << "was removed; its history is not read)" << std::endl;
        }
      }
    }
    // ring = live: the rotating set's cross-fade on the clean ring
    vgd_xf = vsc_rot && cln_ring == 1 && ScRotOn();
    if (ScRotOn()) {
      recipe::Rule(pin, "rad_vet", "vet_gd_rotate_xfade", vgd_xf ? "true" : "false");
    }
  } else {
    // spherical polar, cubed sphere (rays/sc_source.cpp, rays/sc_sph_sweep.cpp)
    vgd_on = VetCurvedRays(pin);
    // vet_bc_diff = face | cell: inner diffusion intensity of the formal solutions at the
    // face (S + mu(-dS/dtau) with S of the face, 1.5 S_a - 0.5 S_b) or from the first
    // cell
    {
      const char *bdd = fix("vet_bc_diff", "face", "cell") ? "face" : "cell";
      std::string bd = pin->GetOrAddString("rad_vet","vet_bc_diff",bdd);
      if (bd.compare("face") == 0) {
        vet_bc_face = true;
      } else if (bd.compare("cell") == 0) {
        vet_bc_face = false;
      } else {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "<rad_vet>/vet_bc_diff must be cell or face"
                  << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }
    // Athena++ x2rat / x3rat (not AthenaK keys) noted for VetRayInit
    for (const char *rk : {"x2rat", "x3rat"}) {
      if (pin->DoesParameterExist("mesh", rk) && pin->GetReal("mesh", rk) != 1.0) {
        vray_rat_keys += std::string(" mesh/") + rk + " = " + pin->GetString("mesh", rk);
      }
    }
    // default of a fresh start on spherical polar: a fixed set (vet_gd_rotate_dt = 0)
    if (vgd_on && ppack->pmesh->use_spherical_polar && !global_variable::restart_run &&
        recipe::NewDefaults(pin) && !pin->DoesParameterExist("rad_vet","vet_gd_rotate_dt")
        && !pin->DoesParameterExist("rad_vet","vet_gd_rotate_every")) {
      pin->GetOrAddString("rad_vet","vet_gd_rotate_dt","0");
      recipe::Log("<rad_vet>/vet_gd_rotate_dt = 0 (default on spherical polar)");
    }
    // default set of a fresh start that names no set key: 3-D spherical polar the
    // staggered GL 7 x 18 (126 directions); 2-D axisymmetric with a phi extent below 2 pi
    // the staggered GL 9 x nphi, nphi nearest 12 with 2 pi/nphi dividing the extent
    // (fatal if none); else the geodesic vet_gd_geo = 3 (92). A restart naming none
    // keeps HEALPix nside 3.
    if (vgd_on && !pin->DoesParameterExist("rad_vet","vet_gd_gl_nmu") &&
        !pin->DoesParameterExist("rad_vet","vet_gd_ls") &&
        !pin->DoesParameterExist("rad_vet","vet_gd_geo")) {
      const auto &ms = ppack->pmesh->mesh_size;
      const double per = ms.x3max - ms.x3min;
      const bool ax2 = ppack->pmesh->use_spherical_polar && !ppack->pmesh->three_d &&
          std::abs(per - 2.0*M_PI) >= 1.0e-8;
      const bool fresh = recipe::NewDefaults(pin) && !global_variable::restart_run;
      const bool sp3 = fresh && ppack->pmesh->use_spherical_polar && !ax2;
      int np = sp3 ? 18 : 0;
      for (int q = 4; q <= 64 && fresh && ax2; ++q) {
        const double m = per*q/(2.0*M_PI);
        if (std::round(m) >= 1.0 && std::fabs(m - std::round(m)) < 1.0e-9 &&
            (np == 0 || std::abs(q - 12) < std::abs(np - 12))) {np = q;}
      }
      if (fresh && ax2 && np == 0) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "<rad_vet>/vet_gd: 2-D axisymmetric, no 2 pi/nphi (nphi 4..64) "
          << "divides the phi extent " << per << ": name the set (vet_gd_gl_nmu and "
          << "vet_gd_gl_nphi)" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      if (fresh && !ax2 && !sp3) {
        pin->GetOrAddInteger("rad_vet","vet_gd_geo",3);
      }
      if (fresh && (ax2 || sp3)) {
        pin->GetOrAddInteger("rad_vet","vet_gd_gl_nmu",sp3 ? 7 : 9);
        pin->GetOrAddInteger("rad_vet","vet_gd_gl_nphi",np);
        pin->GetOrAddBoolean("rad_vet","vet_gd_gl_stagger",true);
      }
      recipe::Log(!fresh ? std::string("<rad_vet>/vet_gd: HEALPix nside 3 (restart input "
                                       "has no key)")
          : (ax2 ? "<rad_vet>/vet_gd_gl_nmu = 9, vet_gd_gl_nphi = " + std::to_string(np) +
                   ", stagger (default on 2-D axisymmetric sp: exact phi walls)"
           : sp3 ? std::string("<rad_vet>/vet_gd_gl_nmu = 7, vet_gd_gl_nphi = 18, "
                               "stagger (default on 3-D spherical polar)")
                 : std::string("<rad_vet>/vet_gd_geo = 3 (default)")));
    }
    // a fresh vet_gd run whose set rotates and names no vet_rotate_avg averages 4 rotated
    // sets (with the time clock: the cross-fade)
    if (vgd_on && recipe::NewDefaults(pin) && !global_variable::restart_run &&
        !pin->DoesParameterExist("rad_vet","vet_rotate_avg")) {
      const bool rdt = !pin->DoesParameterExist("rad_vet","vet_gd_rotate_dt") ||
          pin->GetString("rad_vet","vet_gd_rotate_dt") == "auto" ||
          pin->GetReal("rad_vet","vet_gd_rotate_dt") > 0.0;
      const bool rev = pin->DoesParameterExist("rad_vet","vet_gd_rotate_every") &&
          pin->GetInteger("rad_vet","vet_gd_rotate_every") > 0;
      if (rdt || rev) {
        pin->GetOrAddInteger("rad_vet","vet_rotate_avg",4);
        recipe::Log("<rad_vet>/vet_rotate_avg = 4 (default with a rotating vet_gd set)");
      }
    }
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_gl_nmu")) {
      vgd_gl_nmu = pin->GetInteger("rad_vet","vet_gd_gl_nmu");
    }
    if (vgd_on && vgd_gl_nmu > 0) {
      vgd_gl_nphi = pin->GetOrAddInteger("rad_vet","vet_gd_gl_nphi",vgd_gl_nphi);
      vgd_gl_stag = pin->GetOrAddBoolean("rad_vet","vet_gd_gl_stagger",vgd_gl_stag);
    }
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_ls")) {
      vgd_ls = pin->GetInteger("rad_vet","vet_gd_ls");
    }
    // vet_gd_geo = n: geodesic set (vgd_ls = -n)
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_geo")) {
      const int ng_ = pin->GetInteger("rad_vet","vet_gd_geo");
      if (ng_ > 0) {vgd_ls = -ng_;}
    }
    // one direction set: the product set takes precedence over vet_gd_ls / vet_gd_geo, so
    // naming both would silently ignore the latter (rule 12: FATAL, name one; 0 = off)
    if (vgd_on && vgd_gl_nmu > 0 && vgd_ls != 0) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
                << "<rad_vet>: both a product set (vet_gd_gl_nmu = " << vgd_gl_nmu
                << ") and " << ((vgd_ls > 0) ? "vet_gd_ls" : "vet_gd_geo") << " are named; "
                << "the product set would be used and the other ignored. Name one set "
                << "(vet_gd_ls = 0 / vet_gd_geo = 0 for the product set)" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_rotate_every")) {
      vgd_rot = pin->GetInteger("rad_vet","vet_gd_rotate_every");
    }
    // rotation keys (VetRotInit): vet_gd_rotate_dt = <dt_rot> | auto (20 x the first
    // step's dt, recorded) on a physical-time clock; default auto on a fresh vet_gd run
    // naming neither _dt nor _every and no vet_gd_beam. Sub-keys _t0, _align, _stretch,
    // _slope.
    VetRotInit(pin);   // shared with vet_sc (rays/sc_directions.cpp)
    // clean sp / cs, fresh, rotating on the time clock: vet_rotate_avg = 4 (recorded)
    const bool clk = vgd_on && ScRotOn() && (vgd_rot_dt > 0.0 || vgd_rot_auto);
    if (clk && nw) pin->GetOrAddInteger("rad_vet","vet_rotate_avg",4);
    RotAvgParse(pin);   // also after vet_sc's VetRotInit
    // the mean of sets rotating in time is cross-faded from the current to the next ray
    // set over each block (two sweeps per build, fused where ScXffOk allows), except
    // under ring = jump
    vgd_xf = vgd_xff = clk && vra_on && !(cln_ring_named && cln_ring != 1);
    if (ScRotOn()) {
      recipe::Rule(pin, "rad_vet", "vet_gd_rotate_xfade", vgd_xf ? "true" : "false");
    }
    // the cubed sphere with clean_rays = sc: vet_gd's own sweep (intensities to cln_fvi)
    cln_cssc = pmy_pack->pmesh->use_cubed_sphere && vgd_on;
    // (vet_rotate_avg_ema_wb: the ring carries the cells' half ranges, CLN_HO, so that a
    // set change keeps them in a static state, as the moments)
    // (hrflux, any rays: k+ holds those slots; faces take the cells' family half ranges)
    cln_rfh = cln_cssc && vra_ema_wb && !csc_hr;
    // ring unnamed: live where the vet_gd rays rotate in time with a cross-fade
    // (decided before a restart file's channels are counted)
    if (!cln_ring_named && vgd_on && vra_on && g_vra_adv &&
        vgd_xf && vra_k <= VET_RA_NF) {
      cln_ring = 1;
    }
    // vet_bc_bath: the top shell's inward rays start from the incident bath
    // implicit_ebath_x1max of a Marshak outer x1
    if (vgd_on) {
      vgd_tbath = pin->GetOrAddBoolean("rad_vet", "vet_bc_bath",
                                       fix("vet_bc_bath", "true", "false"));
    }
    // vet_bc_inner / vet_bc_reflect shared with vet_sc (VetBcInit; alias vet_gd_inner).
    if (vgd_on) {VetBcInit(pin, true);}
    if (vgd_on) vgd_allow_clamp =
        pin->GetOrAddBoolean("rad_vet","vet_gd_allow_clamp",vgd_allow_clamp);
    // an sp full sphere: the global band
    {
      Mesh *pm = ppack->pmesh;
      vgd_gband = vgd_on && pm->use_spherical_polar && pm->use_polar_boundary &&
      pin->GetOrAddString("mesh", "ix2_bc", "") == "polar" &&
      pin->GetOrAddString("mesh", "ox2_bc", "") == "polar" &&
      pin->GetOrAddString("mesh", "ix3_bc", "") == "periodic" &&
      std::abs(pm->mesh_size.x3max - pm->mesh_size.x3min - 2.0*M_PI) < 1.0e-8;
      if (vgd_on) {
        recipe::Rule(pin, "rad_vet", "vet_gd_band_global", vgd_gband ? "true" : "false");
      }
    }
    // vet_gd_band_ring (read only when named, ScInit): band intensities lent per shell
    // from a few slabs; unnamed: on where it applies
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_band_ring")) {
      vgd_ring_par = pin->GetBoolean("rad_vet","vet_gd_band_ring");
      const auto *pm = ppack->pmesh;
      if (vgd_ring_par && pm->use_cubed_sphere && pm->mesh_indcs.nx1 != pm->mb_indcs.nx1) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "<rad_vet>/vet_gd_band_ring = true: the cubed sphere "
                  << "with several MeshBlocks along x1 has no band ring (no compact "
                  << "lists, the dense band)" << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }
    vgd_hcomp = vgd_on ? 2 : 0;   // (ScInit switches it off where it does not apply)
    // defaults of a fresh 3-D spherical-polar run: wall_interp; with a fixed product set
    // wall_sym, and theta_seam_sym on a theta-periodic wedge centred on the equator with
    // a set that is its equatorial mirror (odd nmu, or no stagger)
    const auto &msz = ppack->pmesh->mesh_size;
    const bool w3 = nw && vgd_on && ppack->pmesh->use_spherical_polar &&
                    ppack->pmesh->three_d && !ppack->pmesh->use_polar_boundary;
    const bool wgl = w3 && vgd_gl_nmu > 0 && !ScRotOn();
    if (vgd_on) vgd_wint = pin->GetOrAddBoolean("rad_vet","vet_gd_wall_interp",w3);
    if (vgd_on) vgd_wsym = pin->GetOrAddBoolean("rad_vet","vet_gd_wall_sym",
        wgl && vgd_wint);
    if (vgd_on) vgd_wst = pin->GetOrAddBoolean("rad_vet","vet_gd_theta_seam_sym",
        wgl && vgd_wint && (vgd_gl_nmu%2 == 1 || !vgd_gl_stag) &&
        ppack->pmesh->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic &&
        std::fabs(msz.x2min + msz.x2max - M_PI) <= 1.0e-12);
    // vet_gd_theta_wall: periodic | mirror (specular) | vacuum (no incoming intensity at
    // a physical theta wall) | extrap (zero gradient)
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_theta_wall")) {
      const std::string tw = pin->GetString("rad_vet","vet_gd_theta_wall");
      if (tw.compare("mirror") == 0) {
        vgd_thmir = true;
      } else if (tw.compare("vacuum") == 0) {
        vgd_thvac = 1;
      } else if (tw.compare("extrap") == 0) {
        vgd_thvac = 2;
      } else if (tw.compare("periodic") != 0) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "<rad_vet>/vet_gd_theta_wall must be periodic, mirror,"
                  << " vacuum or extrap" << std::endl;
        std::exit(EXIT_FAILURE);
      }
    } else if (vgd_on && pmy_pack->pmesh->use_spherical_polar &&
               !pmy_pack->pmesh->use_polar_boundary) {
      // unnamed: a reflecting theta wall mirrors, a periodic one wraps
      vgd_thmir = (pmy_pack->pmesh->mesh_bcs[BoundaryFace::inner_x2] ==
                   BoundaryFlag::reflect);
    }
    // exact halo lists where they apply (ScInit switches them off elsewhere)
    vgd_hx_on = true;
    // vet_gd_halo_ipc: default on CUDA, HIP without a theta wall (ScSetup keeps it on
    // the raw 3-D sweep only; off-node partners take MPI)
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
    vgd_ipc_on = vgd_on && !vgd_thmir && vgd_thvac == 0;
#endif
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_halo_ipc")) {
      vgd_ipc_on = pin->GetBoolean("rad_vet","vet_gd_halo_ipc");
    }
    if (vgd_on) {vgd_gbx = pin->GetOrAddBoolean("rad_vet", "vet_gd_band_exact", true);}
    // vet_col_lat_cut_thin (RayCut)
  }
  }
}

}  // namespace radvet
