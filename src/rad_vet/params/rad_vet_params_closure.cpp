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
#include "rad_vet/solve/rad_vet_args.hpp"
#include "utils/recipe.hpp"

namespace radvet {


//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VetBcInit
//! \brief x1 boundary intensity of the formal solutions (vet_sc and vet_gd):
//! rays entering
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
//! \brief the one form of a rotating set (vet_gd_rotate_dt > 0 or auto): one set per
//! rotation block, switched at the step-aligned block boundaries (RotAlignDt); the
//! time-dependent rays' I^n is remapped onto the new set by angular interpolation
//! (HrTdRemap), never re-swept steady. No closure average over sets (an
//! EMA or cross-fade over rotated sets holds each re-swept set's steady-vs-time-dependent
//! mismatch as history and breaks the time order). The keys of the averaged forms were
//! removed (ring, ring_fuse, vet_rotate_avg_ema*, vet_rotate_advance,
//! vet_gd_rotate_xfade*: CheckKeys)

void RadiationVet::RotAvgParse(ParameterInput *pin) {
  const bool rot = (vgd_on || vet_sc) && ScRotOn();
  if (rot && global_variable::my_rank == 0) {
    std::cout << "<rad_vet> rotating set: one set per block of " << vgd_rot_dt
              << ", switched at step-aligned block boundaries; I^n remapped onto the "
              << "new set (angular interpolation)" << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ReadClosureKeys
//! \brief the closure: rays, rotation, boundary emission

void RadiationVet::ReadClosureKeys(ParameterInput *pin) {
  MeshBlockPack *ppack = pmy_pack;
  // closure
  vet_sc = false;
  vet_full = false;
  vet_ncall = 0.0;
  vray_ready = false;
  // C, the only scheme (CheckKeys accepts its keys only at these values): the moments
  // stay the state (E, cell F); their face fluxes take the half ranges of the gd rays,
  // swept as a time-dependent closure with SDIRK2 stages (backward Euler under
  // time_scheme = be), I^0 the first build's steady sweep
  vgd_tds2 = true;
  // rays_td_old (read only when named): where the one build keeps I^{n-1}
  // through the stage-2 sweep: device (default, H200 c467: prod2r3's speed; V in its own
  // array: one ray array more, no host traffic) or host (a pinned copy per step, V over
  // it on the device: less device memory)
  if (pin->DoesParameterExist("rad_vet", "rays_td_old")) {
    const std::string to = pin->GetString("rad_vet", "rays_td_old");
    if (to != "host" && to != "device") {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "<rad_vet>/rays_td_old = " << to << ": name host or device"
        << std::endl;
      std::exit(EXIT_FAILURE);
    }
    vgd_tdoh_on = (to == "host");
  }
  // the stage vector's clip count: made before the first dt_retry checkpoint, whose
  // put-back of a View made later is an empty handle (a retried first step)
  vgd_tdl = DvceArray1D<Real>("vet_hr_tdl", 1);
  // rays_td_init = static (default, equilibrium starts: stars, prod): I^0 the first
  // build's steady sweep; local (time-evolving tests: switched-on sources, pulses):
  // I^0_d = the cell's E, isotropic. A restart file with I^n starts from it (HrTdInit).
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
  // ray_rst_light (read only when named, stop): a restart file whose rays' old light is of
  // other directions than this run's, or of unknown ones, stops the run (ScInit); drop:
  // that light is not read, the rays start as from a file without any.  A file of this
  // run's frame is read either way, so later restarts of the run go on bitwise
  if (pin->DoesParameterExist("rad_vet","ray_rst_light")) {
    const std::string rl = pin->GetString("rad_vet","ray_rst_light");
    vgd_rstdrop = (rl == "drop");
    if (!vgd_rstdrop && rl != "stop") {
      std::cout << "### FATAL ERROR <rad_vet>/ray_rst_light = '" << rl << "': name stop "
                << "or drop" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  // ray_local on a Cartesian mesh: the slab's own rays with ray_local's 126 GLL rings
  // (ScCartInit; the frame is the global one, no turn).  ray_book_local there: not built
  // yet (the slab's ray_book would act in its place): refused
  if (!sph_geom && pin->DoesParameterExist("rad_vet", "ray_book_local") &&
      pin->GetBoolean("rad_vet", "ray_book_local")) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "<rad_vet>/ray_book_local = true: not on a Cartesian mesh "
              << "yet" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (!sph_geom) {
    // a Cartesian mesh (the slab, rays/sc_cart_setup.cpp)
    vet_sc = true;
    VetRotInit(pin);   // the vet_gd rotation keys and defaults
    RotAvgParse(pin);  // a rotating set: one set per block, I^n remapped
  } else {
    // spherical polar, cubed sphere (rays/sc_source.cpp, rays/sc_sph_sweep.cpp)
    vgd_on = VetCurvedRays(pin);
    // ray_local (prototype, default off; read only when named): 3-D spherical polar
    // directions fixed in the local frame, angular advection (rays/sc_loc_sweep.cpp)
    if (vgd_on && pin->DoesParameterExist("rad_vet","ray_local")) {
      vgd_loc = pin->GetBoolean("rad_vet","ray_local");
    }
  }
  // ray_jiang_lean's keys: one block for every geometry (USER 12-19); the geometry's setup
  // decides where a fix applies (spherical polar and the cubed sphere: ScInit; the
  // Cartesian slab: ScCartInit)
  {
    const bool lon = vgd_on || !sph_geom;
    const bool lloc = vgd_loc || (!sph_geom && pin->DoesParameterExist("rad_vet",
                                                                     "ray_local") &&
                                  pin->GetBoolean("rad_vet", "ray_local"));
    // ray_jiang_lean (rays/sc_jlx.hpp): Jiang's ray on today's sweep (ScSweepSp,
    // vet_foot_shell, its band, halo and closure): the 126 GLL directions held at their
    // local index, the foot at the same index d, the explicit angular term at the foot;
    // without ray_local.  The default ray scheme (USER 12-19) where it is legal: unnamed,
    // on with curved rays and no ray_local, and turned off again at setup (ScInit, one
    // line) off 3-D spherical polar or where its needs fail (sc_setup.cpp); named true,
    // those needs are fatal; named false: today's rays
    bool jlx_def = false;
    if (lon && !lloc && !pin->DoesParameterExist("rad_vet","ray_jiang_lean")) {
      vgd_jlx = true;
      jlx_def = true;
    }
    if (lon && pin->DoesParameterExist("rad_vet","ray_jiang_lean")) {
      vgd_jlx = pin->GetBoolean("rad_vet","ray_jiang_lean");
      if (vgd_jlx && lloc) {
        std::cout << "### FATAL ERROR <rad_vet> ray_jiang_lean replaces ray_local: not both"
                  << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }
    // the lean ray's mu term: the share of the ring's mu cell that the exact vacuum map
    // r^2 (1 - mu^2) = r_u^2 (1 - mu'^2) sends below the ring (ScLocMuTable's weights; bit
    // 1 of vgd_jlx_mu; F_vac 0.020 -> 0.0027 against Jiang's upwind rate a_mu Lr, no
    // s/step cost); its gain read at the foot's nearest corner only, the light of index d
    // still bilinear (bit 2; -6 % s/step against every corner, geo gates unchanged)
    vgd_jlx_mu = 1 | 2;
    // ray_jiang_lean_limb (read only when named, true): the core's limb mu_c = sqrt(1 -
    // x1min^2/r^2) as a known edge inside the ring that straddles it: the first outward
    // shell's limb ring split into its lit and turned parts (ScJlxConeSplit), and in the
    // mu transfer that ring as two levels (dark below mu_c, lit above, its mean kept), so
    // the uniform-ring map does not smear the cone (bit 8 of vgd_jlx_mu; ScJlx::Edge)
    // (the mu transfer's part with no ray cut only: ScJlxLimbRows)
    // (default true with lean, with ray_jiang_lean_turn: USER 12-19, RJV5 +3.0 % m35
    // accepted; limb + turn order_steady_loc 1.99, E_vac 0.0154; either alone fails)
    if (vgd_jlx && (!pin->DoesParameterExist("rad_vet","ray_jiang_lean_limb") ||
                    pin->GetBoolean("rad_vet","ray_jiang_lean_limb"))) {
      vgd_jlx_mu |= 8;
    }
    // ray_jiang_lean_walk (read only when named, 2): 2 | 3 | 4, ScSegFinish's chord walk
    // (sc_ray.hpp: the line's chord through the cells it crosses, each with its chi and S;
    // 3 turned rays keep the segment, 4 turned rays walk their own column and first side
    // cells) in vet_foot_shell's shells whose stencils hold a material edge and in the
    // general kernel (bits 32..128 of vgd_jlx_mu); 0: today's one segment
    // (default 2 with lean and its lean_g kernels: USER 12-19, RJWF1 bsg walk2 0.458 =
    // default 0.458 after the edge-flag fix, free on m35 / t9 / zams; named 0: no walk)
    if (vgd_jlx) {
      const bool wn = pin->DoesParameterExist("rad_vet","ray_jiang_lean_walk");
      const int w = wn ? pin->GetInteger("rad_vet","ray_jiang_lean_walk")
                       : ((vgd_jlx_mu & 2) ? 2 : 0);
      // (5, TEST: walk 2, the walked reader the line walk's own light, ScSegFinish wk 5)
      if (w != 0 && (w < 2 || w > 5)) {
        std::cout << "### FATAL ERROR <rad_vet> ray_jiang_lean_walk = 0, 2, 3, 4 or 5"
                  << std::endl;
        std::exit(EXIT_FAILURE);
      }
      vgd_jlx_mu |= (w << 5);
    }
    // ray_book_lite (read only when named, false): with the walk (ray_jiang_lean_walk
    // >= 2), a walked reader keeps the line walk's light and the slab's face sums book
    // the same line's crossings (ScSegFinish bit 8, ScSlabFaceSum)
    if (pin->DoesParameterExist("rad_vet","ray_book_lite")) {
      vgd_blite = pin->GetBoolean("rad_vet","ray_book_lite");
    }
    // ray_book_lat (read only when named, false; sp with ray_jiang_lean and ray_book_lite):
    // the lateral face sums are the readers' lines' own crossings and the foot's donor-cell
    // shift in the upwind shell (ScBookLat), as the Cartesian slab's (ScSlabFaceSum), not
    // the upwind cells' light; the x1 crossing at the line's column
    if (pin->DoesParameterExist("rad_vet","ray_book_lat")) {
      vgd_bkl = pin->GetBoolean("rad_vet","ray_book_lat");
    }
    // thin_ej (read only when named, false): after the solve, each cell's E moves toward
    // the rays' J by q = e^-(tau/thin_ej_tau), tau = chi_T dx1 (J > 0 and finite only):
    // in thin cells the rays' J is the light, and the E rows' pile where the rays'
    // feet do not conserve (geo_wall_cs i = 0 row) goes.  E only: the gas and the face
    // fluxes are untouched, the change is booked (vet-positivity ledger, thin_ej)
    if (pin->DoesParameterExist("rad_vet","thin_ej")) {
      cln_tej = pin->GetBoolean("rad_vet","thin_ej");
    }
    // thin_ej_mode (read only when named, 0): 0 reset (E only, booked); 1 faces: E above
    // J leaves through the cell's out-going faces into its neighbours (sum zero; a deficit
    // left alone; 3: as 1, and a deficit drawn through the in-going faces from the donors,
    // each giving at most half its E); 4: as 3, an open physical face also carrying its
    // share of an excess out of the mesh; 2 gas: the cell's gas pays or takes the change (total energy kept; no
    // gas, no change)
    if (pin->DoesParameterExist("rad_vet","thin_ej_mode")) {
      cln_tejm = pin->GetInteger("rad_vet","thin_ej_mode");
    }
    if (pin->DoesParameterExist("rad_vet","thin_ej_tau")) {   // (read only when named, 1)
      cln_tejt = fmax(pin->GetReal("rad_vet","thin_ej_tau"), 1.0e-30);
    }
    // ray_fvc (read only when named, false): the one exact-crossing walk (Cartesian slab,
    // rays/sc_fvc_cart.cpp); the E rows then take the rays' booked face sums
    // (ray_face_own true unless named)
    // ray_trk (read only when named, false): shared straight tracks (sp wedge;
    // rays/sc_trk.cpp); the rows read its face sums as ray_fvc's.  ray_trk_nc, _npsi, _nt
    // the line set, ray_trk_store GB of light per batch, ray_trk_leaves
    // the runs of lines added as a tree (>= the ranks)
    // (the angle: also without ray_trk, as a star's deck names it for either rays)
    if (pin->DoesParameterExist("rad_vet","ray_trk_ang")) {
      trk_angn = true;
      trk_ang = pin->GetReal("rad_vet","ray_trk_ang");
    }
    if (pin->DoesParameterExist("rad_vet","ray_trk") &&
        pin->GetBoolean("rad_vet","ray_trk")) {
      vgd_trk = vgd_fvc = true;
      trk_lagh = vgd_tdoh_on;   // (their light's lag; the states of the cells are small)
      vgd_tdoh_on = false;
      if (!pin->DoesParameterExist("rad_vet","ray_face_own")) {cln_rfown = true;}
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
          const int ff = cln_ffon ? std::atoi(std::getenv("TRK_FF")) : 0;
          cln_ffdon = trk_fl && (ff == 2 || ff == 4);
          cln_ffrad = ff > 2;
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
      if (pin->DoesParameterExist("rad_vet","dbg_fvc_wire")) {
        fvc_wire = pin->GetBoolean("rad_vet","dbg_fvc_wire");
      }
    } else if (pin->DoesParameterExist("rad_vet","ray_fvc")) {
      vgd_fvc = pin->GetBoolean("rad_vet","ray_fvc");
      if (vgd_fvc && !pin->DoesParameterExist("rad_vet","ray_face_own")) {cln_rfown = true;}
      // (diagnostics, read only when named: ray_fvc_dbg bits 1 no face slopes, 2 constant
      // S, 4 minmod face slopes (MC otherwise) (8: retired, the upper in-plane neighbour is unshifted always); ray_fvc_npass passes per build)
      if (pin->DoesParameterExist("rad_vet","ray_fvc_dbg")) {
        fvc_dbg = pin->GetInteger("rad_vet","ray_fvc_dbg");
      }
      if (pin->DoesParameterExist("rad_vet","ray_fvc_npass")) {
        fvc_np = pin->GetInteger("rad_vet","ray_fvc_npass");
      }
      if (pin->DoesParameterExist("rad_vet","ray_fvc_wave")) {
        fvc_wv = pin->GetInteger("rad_vet","ray_fvc_wave");
      }
      // dbg_fvc_wire (TEST only, read only when named, false): the wiring check of
      // ray_fvc (rays/sc_fvc_wire.cpp): every output of the path the walk replaces is
      // NaN where that path would make it, and the rows count their reads of the walk's
      // books (one line per stage on rank 0, FVCWIRE)
      if (pin->DoesParameterExist("rad_vet","dbg_fvc_wire")) {
        fvc_wire = vgd_fvc && pin->GetBoolean("rad_vet","dbg_fvc_wire");
      }
    }
    // closure_line_ratio (read only when named; default: with ray_trk): the closure's
    // course in time by the light's size and the ratios to it, not by the raw moments
    // (ClosureLine).  Free in the settled state (evolved m35, steps 25 to 48: .990 s a step
    // with it, .995 without); the first steps after a change of rays take 4 % more
    cln_lrat = vgd_trk;
    if (pin->DoesParameterExist("rad_vet","closure_line_ratio")) {
      cln_lrat = pin->GetBoolean("rad_vet","closure_line_ratio");
    }
    // ray_face_own (read only when named, false): FaceBracket fits the half ranges to the
    // rays' own face sum (RayFace), not RayFaceDepth's blend with the cells' fluxes
    if (pin->DoesParameterExist("rad_vet","ray_face_own")) {
      cln_rfown = pin->GetBoolean("rad_vet","ray_face_own");
    }
    // ray_face_own_mask (bisect, read only when named, 7): 1 the face sum, 2 face_in off,
    // 4 the donors' E_old blend
    if (pin->DoesParameterExist("rad_vet","ray_face_own_mask")) {
      cln_rfmask = pin->GetInteger("rad_vet","ray_face_own_mask");
    } else if (vgd_fvc) {
      // ray_fvc: 3 = the booked face sum, face_in off; no donors' E_old blend (bit 4): J is
      // the cell mean, which E tracks, so the blend would only move E off J
      cln_rfmask = 3;
    }
    // ray_jiang_lean_walk_sel (read only when named, false): with ray_jiang_lean_walk, the
    // plain shells' readers walk only where their own cell's chi or S differs from a foot
    // corner's by more than the corner rule's ratio (bit 512 of vgd_jlx_mu)
    if (vgd_jlx && pin->DoesParameterExist("rad_vet","ray_jiang_lean_walk_sel") &&
        pin->GetBoolean("rad_vet","ray_jiang_lean_walk_sel")) {
      vgd_jlx_mu |= 512;
    }
    // ray_jiang_lean_edge_s (default true with the walk; USER 12-19): the walk's edge flag
    // also where a quad's source S spreads by more than kVetCornerRatio (a hot spot of
    // low chi contrast; rays/sc_edge.hpp), not only chi (bit 1024 of vgd_jlx_mu)
    if (vgd_jlx && ((vgd_jlx_mu >> 5) & 7) != 0 &&
        (!pin->DoesParameterExist("rad_vet","ray_jiang_lean_edge_s") ||
         pin->GetBoolean("rad_vet","ray_jiang_lean_edge_s"))) {
      vgd_jlx_mu |= 1024;
    }
    // ray_jiang_lean_wrap (default true with lean on a periodic theta wedge, USER 12-19):
    // a back chord that leaves the periodic theta wedge continues in the image with the
    // same (r, theta, phi) components, as the periodic seam of the local frame
    // (ScJlx::Wrap; the sweep's feet and the exact halo's marks; bit 256 of vgd_jlx_mu;
    // the wall test's seam cells J 0.64-0.78 -> 0.82-0.93 of exact; RJWR1 m35 +0.9 %,
    // t9 +3.0 %, bsg +0.1 % s/step); false: the straight chord past the wall, read at the
    // image cells.  Unnamed (bit 8192): off without a theta wedge (the cubed sphere, the
    // Cartesian slab; the full sphere has no theta wall); named true there: refused
    if (vgd_jlx && (!pin->DoesParameterExist("rad_vet","ray_jiang_lean_wrap") ||
                    pin->GetBoolean("rad_vet","ray_jiang_lean_wrap"))) {
      vgd_jlx_mu |= 256;
      if (!pin->DoesParameterExist("rad_vet","ray_jiang_lean_wrap")) {vgd_jlx_mu |= 8192;}
    }
    // ray_jiang_lean_turn (read only when named, true): a reader ring cut by the turning
    // mu mu_t = sqrt(1 - r_u^2/r^2) keeps the exact map for its part above mu_t
    // (ScLocMuTable's mu 3 rows) and takes the turned part's share from the mirror at the
    // foot, instead of Jiang's a_mu rate (bit 16 of vgd_jlx_mu)
    // (default true with lean, with ray_jiang_lean_limb)
    if (vgd_jlx && (!pin->DoesParameterExist("rad_vet","ray_jiang_lean_turn") ||
                    pin->GetBoolean("rad_vet","ray_jiang_lean_turn"))) {
      vgd_jlx_mu |= 16;
    }
    // ray_jiang_lean_turn_jr (TEST, read only when named, false; with _turn): the part
    // above mu_t of a ring cut by mu_t by Jiang's a_mu rate (as with the turn off), not
    // the map row whose image lands on the foot's near-tangent rings; the turned share
    // stays the mirror's (bit 32768 of vgd_jlx_mu; ScJlx::G)
    if (vgd_jlx && pin->DoesParameterExist("rad_vet","ray_jiang_lean_turn_jr") &&
        pin->GetBoolean("rad_vet","ray_jiang_lean_turn_jr")) {
      vgd_jlx_mu |= 32768;
    }
    // (bit 4096: the lean ray by default, not named; ScInit may turn it off)
    if (jlx_def) {vgd_jlx_mu |= 4096;}
    if (vgd_jlx) {
      // (the Cartesian slab, ScCartInit: the walk only; limb, turn, wrap, walk_sel and
      // edge_s have no core, wedge or edge scan there)
      auto b = [&](const int k) {
        return std::string((sph_geom && (vgd_jlx_mu & k)) ? "on" : "off");
      };
      recipe::Log(std::string("<rad_vet>/ray_jiang_lean set (") +
                  (jlx_def ? "default" : "named") + "): limb " + b(8) + ", turn " +
                  b(16) + ", walk " +
                  std::to_string((vgd_jlx_mu >> 5) & 7) + ", wrap " + b(256) +
                  ", walk_sel " + b(512) + ", edge_s " + b(1024));
    }
  }
  if (sph_geom) {
    // ray_local_jout (read only when named, false; output only): the rays' raw J, K, H
    // into vet_cell, as the Cartesian slab's, for the vet_vsc output (local or not)
    if (vgd_on && pin->DoesParameterExist("rad_vet","ray_local_jout")) {
      vgd_loc_jo = pin->GetBoolean("rad_vet","ray_local_jout");
    }
    if (vgd_loc) {
      std::string bad0;
      if (pin->DoesParameterExist("rad_vet","ray_local_mu")) {
        vgd_loc_mu = pin->GetInteger("rad_vet","ray_local_mu");
      }
      // ray_local_cons (read only when named, false; true with ray_book_local unless named,
      // BookLocalDefaults; ray_local_mu 3): the foot's light
      // conserved per donor: each ring's psi read is its light over the reader's psi cell
      // (ScLocGrid::RingC), and with ray_book_local an outward turned reader whose ring's
      // mu cell straddles the turning mu takes the part above it from the foot
      if (pin->DoesParameterExist("rad_vet","ray_local_cons")) {
        vgd_loc_cons = pin->GetBoolean("rad_vet","ray_local_cons");
        if (vgd_loc_cons && vgd_loc_mu != 3) {bad0 += " ray_local_cons needs ray_local_mu=3;";}
      }
      // ray_local_frame = local | global (cubed sphere, read only when named; local): the
      // directions in each cell's panel frame, or (a diagnostic arm) the same 126 rings
      // fixed in the global frame (no turn: today's global-direction rays with the point
      // foot of rays/sc_loc_cs.cpp, so frame and foot can be compared apart)
      if (pin->DoesParameterExist("rad_vet","ray_local_frame")) {
        const std::string fr = pin->GetString("rad_vet","ray_local_frame");
        if (fr != "local" && fr != "global") {bad0 += " ray_local_frame local or global;";}
        vgd_loc_glob = (fr == "global");
      }
      // ray_local_table (read only when named, false): the feet tabulated per theta row
      // (phi-free, bitwise the kernel's own geometry)
      if (pin->DoesParameterExist("rad_vet","ray_local_table")) {
        vgd_loc_tab = pin->GetBoolean("rad_vet","ray_local_table");
      }
      // ray_local_ring (read only when named, false; true with ray_book_local unless
      // named): the band ring (vet_gd_band_ring's compact shells and full-depth slots) for
      // ray_local's intensities, the outward
      // pass's reads of the inward band saved by marks (ScLocRingMarks); same bits
      if (pin->DoesParameterExist("rad_vet","ray_local_ring")) {
        vgd_loc_ring = pin->GetBoolean("rad_vet","ray_local_ring");
      }
      // ray_book_local (read only when named, false; with rad_vet/ray_book): the books in
      // the local frame (rays/sc_book_loc.inc): each shell's walks recorded once per set
      // and cut, the readers as a feet kernel and a walk kernel
      if (pin->DoesParameterExist("rad_vet","ray_book_local")) {
        vgd_bkloc = pin->GetBoolean("rad_vet","ray_book_local");
      }
      // ray_book_local_jown (true with ray_book_local unless named, BookLocalDefaults): the
      // books' J by labels from the pieces in each line's reader's own shell (and the
      // coverage the same): the pieces below the reader carry the reader's ring light,
      // remapped for the reader's radius
      if (pin->DoesParameterExist("rad_vet","ray_book_local_jown")) {
        vgd_bkjo = pin->GetBoolean("rad_vet","ray_book_local_jown");
      }
      // ray_book_local_tlab (true with ray_book_local unless named): each piece's direction
      // label recorded in the walk table (ScBkLLab once per table, not per walk; the same
      // labels, the same bits)
      if (pin->DoesParameterExist("rad_vet","ray_book_local_tlab")) {
        vgd_bktlab = pin->GetBoolean("rad_vet","ray_book_local_tlab");
      }
      const auto *pm = ppack->pmesh;
      if (vgd_bkloc && pm->use_cubed_sphere) {bad0 += " ray_book_local not on the cubed sphere yet;";}
      std::string bad = bad0;
      if (!(pm->use_spherical_polar || pm->use_cubed_sphere) || !pm->three_d) {
        bad += " a 3-D spherical polar or cubed-sphere mesh;";
      }
      if (pm->use_polar_boundary) {bad += " no poles (use_polar_boundary);";}
      if (vgd_loc_mu < 0 || vgd_loc_mu > 3) {bad += " ray_local_mu 0 .. 3;";}
      for (const char *k : {"vet_gd_gl_nmu", "vet_gd_geo", "vet_gd_theta_wall"}) {
        if (pin->DoesParameterExist("rad_vet", k)) {
          bad += std::string(" no rad_vet/") + k + " (its own 126 directions, periodic "
                 "walls);";
        }
      }
      if (!bad.empty()) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "<rad_vet>/ray_local = true needs" << bad << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }
    // Athena++ x2rat / x3rat (not AthenaK keys) noted for VetRayInit
    for (const char *rk : {"x2rat", "x3rat"}) {
      if (pin->DoesParameterExist("mesh", rk) && pin->GetReal("mesh", rk) != 1.0) {
        vray_rat_keys += std::string(" mesh/") + rk + " = " + pin->GetString("mesh", rk);
      }
    }
    // default set when no set key is named: 3-D spherical polar the staggered GL 7 x 18
    // (126 directions); 2-D axisymmetric with a phi extent below 2 pi the staggered GL
    // 9 x nphi, nphi nearest 12 with 2 pi/nphi dividing the extent (fatal if none); else
    // the geodesic vet_gd_geo = 3 (92)
    if (vgd_on && !vgd_loc && !pin->DoesParameterExist("rad_vet","vet_gd_gl_nmu") &&
        !pin->DoesParameterExist("rad_vet","vet_gd_geo")) {
      const auto &ms = ppack->pmesh->mesh_size;
      const double per = ms.x3max - ms.x3min;
      const bool ax2 = ppack->pmesh->use_spherical_polar && !ppack->pmesh->three_d &&
          std::abs(per - 2.0*M_PI) >= 1.0e-8;
      const bool sp3 = ppack->pmesh->use_spherical_polar && !ax2;
      int np = sp3 ? 18 : 0;
      for (int q = 4; q <= 64 && ax2; ++q) {
        const double m = per*q/(2.0*M_PI);
        if (std::round(m) >= 1.0 && std::fabs(m - std::round(m)) < 1.0e-9 &&
            (np == 0 || std::abs(q - 12) < std::abs(np - 12))) {np = q;}
      }
      if (ax2 && np == 0) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "<rad_vet>/vet_gd: 2-D axisymmetric, no 2 pi/nphi (nphi 4..64) "
          << "divides the phi extent " << per << ": name the set (vet_gd_gl_nmu and "
          << "vet_gd_gl_nphi)" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      if (!ax2 && !sp3) {
        pin->GetOrAddInteger("rad_vet","vet_gd_geo",3);
      } else {
        pin->GetOrAddInteger("rad_vet","vet_gd_gl_nmu",sp3 ? 7 : 9);
        pin->GetOrAddInteger("rad_vet","vet_gd_gl_nphi",np);
        pin->GetOrAddBoolean("rad_vet","vet_gd_gl_stagger",true);
      }
      recipe::Log(ax2 ? "<rad_vet>/vet_gd_gl_nmu = 9, vet_gd_gl_nphi = " +
                        std::to_string(np) + ", stagger (default on 2-D axisymmetric sp: "
                        "exact phi walls)"
          : sp3 ? std::string("<rad_vet>/vet_gd_gl_nmu = 7, vet_gd_gl_nphi = 18, "
                              "stagger (default on 3-D spherical polar)")
                : std::string("<rad_vet>/vet_gd_geo = 3 (default)"));
    }
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_gl_nmu")) {
      vgd_gl_nmu = pin->GetInteger("rad_vet","vet_gd_gl_nmu");
    }
    if (vgd_on && vgd_gl_nmu > 0) {
      if (ppack->pmesh->use_spherical_polar && ppack->pmesh->three_d) {   // (fresh: sp3)
        pin->FreshDefault("rad_vet", "vet_gd_gl_nphi", "18");
      }
      vgd_gl_nphi = pin->GetOrAddInteger("rad_vet","vet_gd_gl_nphi",vgd_gl_nphi);
      vgd_gl_stag = pin->GetOrAddBoolean("rad_vet","vet_gd_gl_stagger",vgd_gl_stag);
    }
    // vet_gd_geo = n: geodesic set (vgd_ls = -n)
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_geo")) {
      const int ng_ = pin->GetInteger("rad_vet","vet_gd_geo");
      if (ng_ > 0) {vgd_ls = -ng_;}
    }
    // one direction set: the product set takes precedence over vet_gd_geo, so
    // naming both would silently ignore the latter (rule 12: FATAL, name one; 0 = off)
    if (vgd_on && vgd_gl_nmu > 0 && vgd_ls != 0) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl
                << "<rad_vet>: both a product set (vet_gd_gl_nmu = " << vgd_gl_nmu
                << ") and vet_gd_geo are named; "
                << "the product set would be used and the other ignored. Name one set "
                << "(vet_gd_geo = 0 for the product set)" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    // rotation keys (VetRotInit): vet_gd_rotate_dt = <dt_rot> | auto (from the deck's
    // scales, recorded) on a physical-time clock; default 0, a fixed set. A rotating
    // set: one set per block, I^n remapped at a switch (RotAvgParse)
    VetRotInit(pin);   // shared with vet_sc (rays/sc_directions.cpp)
    RotAvgParse(pin);
    // the cubed sphere with clean_rays = sc: vet_gd's own sweep (intensities to cln_fvi)
    cln_cssc = pmy_pack->pmesh->use_cubed_sphere && vgd_on;
    // the x1 ends' entering rays as vet_sc's (VetBcInit)
    if (vgd_on) {VetBcInit(pin, true);}
    // an sp full sphere: the global band
    {
      Mesh *pm = ppack->pmesh;
      vgd_gband = vgd_on && pm->use_spherical_polar && pm->use_polar_boundary &&
      pin->GetOrAddString("mesh", "ix2_bc", "") == "polar" &&
      pin->GetOrAddString("mesh", "ox2_bc", "") == "polar" &&
      pin->GetOrAddString("mesh", "ix3_bc", "") == "periodic" &&
      std::abs(pm->mesh_size.x3max - pm->mesh_size.x3min - 2.0*M_PI) < 1.0e-8;
    }
    // vet_gd_band_ring (read only when named, ScInit): band intensities lent per shell
    // from a few slabs; unnamed: on where it applies
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_band_ring")) {
      vgd_ring_par = pin->GetBoolean("rad_vet","vet_gd_band_ring");
      const auto *pm = ppack->pmesh;
      if (vgd_ring_par && pm->use_cubed_sphere
          && pm->mesh_indcs.nx1 != pm->mb_indcs.nx1) {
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
    // where a wall's image turns the directions, weights that bring the light leaving by
    // it back (ScWallWeights; vgd_wfx, off where no wall turns them)
    // vet_gd_theta_wall: periodic | mirror (specular) | vacuum (no incoming intensity at
    // a physical theta wall)
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_theta_wall")) {
      const std::string tw = pin->GetString("rad_vet","vet_gd_theta_wall");
      if (tw.compare("mirror") == 0) {
        vgd_thmir = true;
      } else if (tw.compare("vacuum") == 0) {
        vgd_thvac = true;
      } else if (tw.compare("periodic") != 0) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "<rad_vet>/vet_gd_theta_wall must be periodic, mirror"
                  << " or vacuum (extrap was removed)" << std::endl;
        std::exit(EXIT_FAILURE);
      }
    } else if (vgd_on && pmy_pack->pmesh->use_spherical_polar &&
               !pmy_pack->pmesh->use_polar_boundary) {
      // unnamed: a reflecting theta wall mirrors, a periodic one wraps
      vgd_thmir = (pmy_pack->pmesh->mesh_bcs[BoundaryFace::inner_x2] ==
                   BoundaryFlag::reflect);
    }
    // rays and moments with different theta walls: light leaks at the wall in the one and
    // not in the other (an error of 1 - 10 % of E in thin gas)
    if (vgd_on && pmy_pack->pmesh->multi_d &&
        pmy_pack->pmesh->use_spherical_polar && !pmy_pack->pmesh->use_polar_boundary) {
      const BoundaryFlag want = vgd_thmir ? BoundaryFlag::reflect :
                                (vgd_thvac ? BoundaryFlag::outflow :
                                             BoundaryFlag::periodic);
      const auto &bcs = pmy_pack->pmesh->mesh_bcs;
      if ((bcs[BoundaryFace::inner_x2] != want || bcs[BoundaryFace::outer_x2] != want) &&
          global_variable::my_rank == 0) {
        std::cout << "CLEAN WARNING theta walls: the rays' are "
                  << (vgd_thmir ? "mirrors" : (vgd_thvac ? "vacuum" : "periodic"))
                  << ", <mesh>/ix2_bc, ox2_bc are not: rays and moments see different "
                  << "walls (<rad_vet>/vet_gd_theta_wall)" << std::endl;
      }
    }
    // exact halo lists where they apply (ScInit switches them off elsewhere)
    vgd_hx_on = true;
    // vet_gd_halo_ipc (read only when named, default off as every production deck; on:
    // CUDA, HIP without a theta wall; ScSetup keeps it on the raw 3-D sweep only;
    // off-node partners take MPI)
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_halo_ipc")) {
      vgd_ipc_on = pin->GetBoolean("rad_vet","vet_gd_halo_ipc");
    }
    // (full sphere: the band's depth is set for this colatitude; nearer the poles
    // lateral reads are clamped and counted, read only when named)
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_band_colat")) {
      vgd_bcolat = pin->GetReal("rad_vet","vet_gd_band_colat");
    }
    // vet_col_lat_cut_thin (RayCut)
  }
}

}  // namespace radvet
