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


//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VetBcInit
//! \brief x1 boundary intensity of the formal solutions (vet_sc and vet_gd): rays entering
//!   at a Marshak inner face take the face's own emission (bath implicit_ebath_x1min, or
//!   black sphere 4 F/c), at a flux face the bottom cell's diffusion intensity; at a
//!   reflecting x1 end the inner end takes the diffusion intensity, the outer end a
//!   specular mirror on vet_sc (vet_gd's global set has no specular images: open)

void RadiationVet::VetBcInit(ParameterInput *pin, const bool gd) {
  vet_bc_mirror_hi = !gd;
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::VetBcEmit
//! \brief the rays entering at the current inner x1 face take its emission: a Marshak
//! face (outflow: nothing enters)

bool RadiationVet::VetBcEmit() const {
  return (ibc_x1min == VET_IBC_OUTFLOW) || (ibc_x1min == VET_IBC_MARSHAK);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RotAvgParse
//! \brief the one form of a rotating set (vet_gd_rotate_dt > 0 or auto), after the
//! closure's rotation keys: the ring, live with the cross-fade, its closure an EMA over
//! the rotated sets (N = 128 blocks, change weight a_ch = min(1, c/eps)); a fixed set
//! has none. The keys of the other forms were removed (ring, vet_rotate_avg_ema,
//! vet_rotate_avg_ema_change_form: computed; vet_rotate_avg, vet_gd_rotate_every:
//! CheckKeys)

void RadiationVet::RotAvgParse(ParameterInput *pin) {
  const bool rot = (vgd_on || vet_sc) && ScRotOn();
  if (rot && global_variable::restart_run && global_variable::my_rank == 0 &&
      !pin->DoesParameterExist("rad_vet","vet_rotate_avg_ema")) {
    std::cout << "### NOTE: <rad_vet>/vet_rotate_avg_ema is not in the restart file: the "
              << "rotating set runs the EMA ring (N = 128)" << std::endl;
  }
  recipe::Rule(pin, "rad_vet", "ring", rot ? "live" : "off");
  recipe::Rule(pin, "rad_vet", "vet_rotate_avg_ema", rot ? "128" : "0");
  recipe::Rule(pin, "rad_vet", "vet_rotate_avg_ema_change_form", "linear");
  if (!rot) return;
  recipe::Rule(pin, "rad_vet", "vet_rotate_advance", "true");
  recipe::Rule(pin, "rad_vet", "vet_rotate_avg_ema_wb", vgd_on ? "true" : "false");
  recipe::Rule(pin, "rad_vet", "vet_gd_rotate_xfade", "true");
  cln_ring = 1;
  vra_ema = vra_on = vgd_xf = true;
  vgd_xff = vgd_on;
  vra_k = 3;   // slot 0 the EMA, slot 1 the change-test aux, slot 2 the Delta
  vra_ema_wb = vgd_on;
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> rotating set: the closure is an exponential moving average "
              << "over the rotated sets on the live ring (N = " << vra_ema_n << ", "
              << "change test eps " << kEmaEps << ")" << std::endl;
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
  // vet_sc on a Cartesian mesh, vet_col with vet_gd = true on a curved one
  {std::string cl = pin->GetOrAddString("rad_vet","closure","sc");
  if (cl.compare("sc") != 0) {
    const bool gd = sph_geom && pin->DoesParameterExist("rad_vet","vet_gd") &&
                    pin->GetBoolean("rad_vet","vet_gd");
    if (!((cl.compare("vet_sc") == 0 && !sph_geom) ||
          (cl.compare("vet_col") == 0 && gd))) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "<rad_vet>/closure = '" << cl << "' was removed (only sc: the "
        << "rays, on every mesh; vet_sc is read as sc on a Cartesian mesh, vet_col with "
        << "vet_gd = true on spherical polar and the cubed sphere).  Name closure = sc"
        << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (global_variable::my_rank == 0) {
      std::cout << "### NOTE: <rad_vet>/closure = " << cl << " is read as sc (the same "
                << "closure under its new name)" << std::endl;
    }
    pin->SetString("rad_vet","closure","sc");
  }
  // C, the only scheme (CheckKeys accepts its keys only at these values): the moments
  // stay the state (E, cell F); their face fluxes take the half ranges of the gd rays,
  // swept as a time-dependent closure with SDIRK2 stages (backward Euler under
  // time_scheme = be), I^0 the first build's steady sweep
  vgd_tds2n = pin->DoesParameterExist("rad_vet","hrflux_rays_td_sdirk2");
  vgd_tds2 = true;
  // the stage vector's clip count: made before the first dt_retry checkpoint, whose
  // put-back of a View made later is an empty handle (a retried first step)
  vgd_tdl = DvceArray1D<Real>("vet_hr_tdl", 1);
  // rays_td_init = static (default, equilibrium starts: stars, prod): I^0 the first
  // build's steady sweep; local (time-evolving tests: switched-on sources, pulses):
  // I^0_d = the cell's E, isotropic. A restart file with I^n starts from it (HrTdInit)
  if (pin->DoesParameterExist("rad_vet","hrflux_rays_td_init")) {
    const std::string ti = pin->GetString("rad_vet","hrflux_rays_td_init");
    vgd_tdloc = (ti == "local");
    if (!vgd_tdloc && ti != "static") {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "<rad_vet>/hrflux_rays_td_init = '" << ti << "': name static "
        << "or local" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  if (!sph_geom) {
    // a Cartesian mesh (the slab, rays/sc_cart_setup.cpp)
    vet_sc = true;
    VetRotInit(pin);   // the vet_gd rotation keys and defaults
    RotAvgParse(pin);  // a rotating set: the ring, live with the cross-fade, and the EMA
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
        recipe::NewDefaults(pin) && !pin->DoesParameterExist("rad_vet","vet_gd_rotate_dt")) {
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
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_gl_nmu")) {
      vgd_gl_nmu = pin->GetInteger("rad_vet","vet_gd_gl_nmu");
    }
    if (vgd_on && vgd_gl_nmu > 0) {
      vgd_gl_nphi = pin->GetOrAddInteger("rad_vet","vet_gd_gl_nphi",vgd_gl_nphi);
      vgd_gl_stag = pin->GetOrAddBoolean("rad_vet","vet_gd_gl_stagger",vgd_gl_stag);
    }
    // <rad_vet>/ray_fv (study) on the curved mesh: rays/sc_fv_sph.cpp
    if (vgd_on && pin->DoesParameterExist("rad_vet","ray_fv")) {
      vgd_fv = pin->GetBoolean("rad_vet","ray_fv");
      vgd_fv_check = pin->GetOrAddBoolean("rad_vet","ray_fv_check",false);
      const std::string fr = pin->GetOrAddString("rad_vet","ray_fv_frame","lab");
      if (fr != "local" && fr != "lab") {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "<rad_vet>/ray_fv_frame must be local or lab" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      vgd_fv_loc = (fr == "local");
      vgd_fv_nit = pin->GetOrAddInteger("rad_vet","ray_fv_nit",2);
      vgd_fv_nsw = pin->GetOrAddInteger("rad_vet","ray_fv_sweeps",8);
      vgd_fv_tol = pin->GetOrAddReal("rad_vet","ray_fv_tol",1.0e-2);
      vgd_fv_gcurv = pin->GetOrAddBoolean("rad_vet","ray_fv_edge_curv",true);
      vgd_fv_o2s = pin->GetOrAddBoolean("rad_vet","ray_fv_o2s",true);
      vgd_fv_o2b = pin->GetOrAddBoolean("rad_vet","ray_fv_o2b",vgd_fv_o2s);
      vgd_fv_o2a = pin->GetOrAddBoolean("rad_vet","ray_fv_o2a",true);
      vgd_fv_o2c = pin->GetOrAddBoolean("rad_vet","ray_fv_o2c",false) && vgd_fv_o2s;
      rd_key = pin->GetOrAddBoolean("rad_vet","ray_drag",false);
      rd_off = pin->GetOrAddInteger("rad_vet","ray_drag_off",8);
      rd_n = pin->GetOrAddInteger("rad_vet","ray_drag_n",8);
      rd_lat = pin->GetOrAddBoolean("rad_vet","ray_drag_lat",true);
      if (rd_key && (!vgd_fv || vgd_fv_loc || !vgd_fv_o2s || rd_off < 2 || rd_n < 1 ||
                     !pmy_pack->pmesh->use_spherical_polar || pmy_pack->pmesh->layered)) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "<rad_vet>/ray_drag needs the sp mesh without layers, "
                  << "ray_fv with ray_fv_frame = lab and ray_fv_o2s, ray_drag_off >= 2, "
                  << "ray_drag_n >= 1" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      vgd_fv_tau0 = pin->GetOrAddReal("rad_vet","ray_fv_tau0",vgd_fv_o2s ? 3.0 : 0.0);
      if (vgd_fv_tau0 > 0.0 && !vgd_fv_o2s) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "<rad_vet>/ray_fv_tau0 needs ray_fv_o2s" << std::endl;
        std::exit(EXIT_FAILURE);
      }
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
    // rotation keys (VetRotInit): vet_gd_rotate_dt = <dt_rot> | auto (20 x the first
    // step's dt, recorded) on a physical-time clock; default auto on a fresh vet_gd run
    // naming no vet_gd_rotate_dt. A rotating set: the ring, live with the cross-fade
    // (each build sweeps the current and the next set, fused where ScXffOk allows), and
    // the EMA closure (RotAvgParse)
    VetRotInit(pin);   // shared with vet_sc (rays/sc_directions.cpp)
    RotAvgParse(pin);
    // the cubed sphere with clean_rays = sc: vet_gd's own sweep (intensities to cln_fvi)
    cln_cssc = pmy_pack->pmesh->use_cubed_sphere && vgd_on;
    // vet_bc_bath: the top shell's inward rays start from the incident bath
    // implicit_ebath_x1max of a Marshak outer x1
    if (vgd_on) {
      vgd_tbath = pin->GetOrAddBoolean("rad_vet", "vet_bc_bath",
                                       fix("vet_bc_bath", "true", "false"));
    }
    // the x1 ends' entering rays as vet_sc's (VetBcInit)
    if (vgd_on) {VetBcInit(pin, true);}
    // an sp full sphere: the global band (ray_fv: the exact lists, one ghost cell)
    {
      Mesh *pm = ppack->pmesh;
      vgd_gband = vgd_on && !vgd_fv && pm->use_spherical_polar &&
      pm->use_polar_boundary &&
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
    // the wall ghosts from the 3 nearest directions, the phi walls mirror-paired
    // (vet_gd_wall_sym) and a periodic theta seam taken from both sides
    // (vet_gd_theta_seam_sym), where they apply (ScInit): symmetric and exact
    vgd_wint = vgd_wsym = vgd_wst = vgd_on;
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
