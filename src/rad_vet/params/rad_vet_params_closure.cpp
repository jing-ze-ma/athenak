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
  // closure_builds: 1 one ray build per step (default), 2 the stage-2 closure sweep
  // (rotating sets take it with either value); read
  // without GetOrAdd so a restart file keeps the keys it was written with
  if (pin->DoesParameterExist("rad_vet","closure_builds")) {
    cln_builds = pin->GetInteger("rad_vet","closure_builds");
    if (cln_builds != 1 && cln_builds != 2) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "<rad_vet>/closure_builds = " << cln_builds << ": name 1 or 2"
        << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  // closure_one (closure_builds = 1): late (default) the one build is stage 2's BDF2
  // sweep; early the stage-1 sweep (HrTdOneReady); late_bdf diagnostic
  {
    const std::string co = pin->DoesParameterExist("rad_vet","closure_one")
                           ? pin->GetString("rad_vet","closure_one") : "late";
    if (co != "early" && co != "late" && co != "late_bdf") {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "<rad_vet>/closure_one = " << co
        << ": name early, late or late_bdf"
        << std::endl;
      std::exit(EXIT_FAILURE);
    }
    cln_late = (co == "late" || co == "late_bdf") && cln_builds == 1;
    cln_ldiag = cln_late && co == "late_bdf";
  }
  // rays_td_old (read only when named): where closure_one = late keeps I^{n-1}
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
  // closure_fsc_persist (read only when named): ClosureFill's blend array held across
  // calls (true) or a per-call View (false, default, H200 c467: holding it costs 3.4 GB
  // per GPU for 0.2 %)
  if (pin->DoesParameterExist("rad_vet", "closure_fsc_persist")) {
    cln_fsc_persist = pin->GetBoolean("rad_vet", "closure_fsc_persist");
  }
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
    // ray_jiang_lean_mu (read only when named, 1): 1, the lean ray's mu term the share of
    // the ring's mu cell that the exact vacuum map r^2 (1 - mu^2) = r_u^2 (1 - mu'^2) sends
    // below the ring (ScLocMuTable's weights; RJL6: no s/step cost, F_vac 0.020 -> 0.0027);
    // 0: Jiang's upwind rate a_mu Lr
    vgd_jlx_mu = 1;
    if (vgd_jlx && pin->DoesParameterExist("rad_vet","ray_jiang_lean_mu")) {
      vgd_jlx_mu = pin->GetInteger("rad_vet","ray_jiang_lean_mu") & 1;
    }
    // ray_jiang_lean_g (read only when named, true): the angular gain read at the foot's
    // nearest corner only, the light of index d still bilinear (bit 2 of vgd_jlx_mu;
    // RJL3: -6 % s/step against every corner, geo gates unchanged); false: every corner
    vgd_jlx_mu |= 2;
    if (vgd_jlx && pin->DoesParameterExist("rad_vet","ray_jiang_lean_g") &&
        !pin->GetBoolean("rad_vet","ray_jiang_lean_g")) {
      vgd_jlx_mu &= ~2;
    }
    // ray_jiang_lean_lb (read only when named, 1): 0, the lean vet_foot_shell without
    // today's launch bound (128 x 6 on Hopper; bit 4 of vgd_jlx_mu); the same arithmetic
    if (vgd_jlx && pin->DoesParameterExist("rad_vet","ray_jiang_lean_lb") &&
        pin->GetInteger("rad_vet","ray_jiang_lean_lb") == 0) {
      vgd_jlx_mu |= 4;
    }
    // ray_jiang_lean_limb (read only when named, true): the core's limb mu_c = sqrt(1 -
    // x1min^2/r^2) as a known edge inside the ring that straddles it: the first outward
    // shell's limb ring split into its lit and turned parts (ScJaConeSplit), and in the
    // mu transfer that ring as two levels (dark below mu_c, lit above, its mean kept), so
    // the uniform-ring map does not smear the cone (bit 8 of vgd_jlx_mu; ScJlx::Edge)
    // (default true with lean, with ray_jiang_lean_turn: USER 12-19, RJV5 +3.0 % m35
    // accepted; limb + turn order_steady_loc 1.99, E_vac 0.0154; either alone fails)
    if (vgd_jlx && (!pin->DoesParameterExist("rad_vet","ray_jiang_lean_limb") ||
                    pin->GetBoolean("rad_vet","ray_jiang_lean_limb"))) {
      vgd_jlx_mu |= 8;
    }
    // ray_jiang_lean_walk (read only when named, 0): 2 | 3 | 4, ScSegFinish's chord walk
    // (sc_ray.hpp: the line's chord through the cells it crosses, each with its chi and S;
    // 3 turned rays keep the segment, 4 turned rays walk their own column and first side
    // cells) in vet_foot_shell's shells whose stencils hold a material edge and in the
    // general kernel (bits 32..128 of vgd_jlx_mu); 0: today's one segment
    if (vgd_jlx && pin->DoesParameterExist("rad_vet","ray_jiang_lean_walk")) {
      const int w = pin->GetInteger("rad_vet","ray_jiang_lean_walk");
      if (w != 0 && (w < 2 || w > 4)) {
        std::cout << "### FATAL ERROR <rad_vet> ray_jiang_lean_walk = 0, 2, 3 or 4"
                  << std::endl;
        std::exit(EXIT_FAILURE);
      }
      vgd_jlx_mu |= (w << 5);
      if (w != 0 && !(vgd_jlx_mu & 2)) {
        std::cout << "### FATAL ERROR <rad_vet> ray_jiang_lean_walk needs ray_jiang_lean_g "
                  << "(its kernels)" << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }
    // ray_jiang_lean_walk_sel (read only when named, false): with ray_jiang_lean_walk, the
    // plain shells' readers walk only where their own cell's chi or S differs from a foot
    // corner's by more than the corner rule's ratio (bit 512 of vgd_jlx_mu)
    if (vgd_jlx && pin->DoesParameterExist("rad_vet","ray_jiang_lean_walk_sel") &&
        pin->GetBoolean("rad_vet","ray_jiang_lean_walk_sel")) {
      vgd_jlx_mu |= 512;
    }
    // ray_jiang_lean_ord (read only when named, auto): the plain shells' reader list by
    // direction with the chord walk (warps of like walks; the same numbers), else the code
    // order; 0 the code order, 1 by ring, 2 by direction (bits 65536, 131072, 262144)
    if (vgd_jlx && pin->DoesParameterExist("rad_vet","ray_jiang_lean_ord")) {
      const int o = pin->GetInteger("rad_vet","ray_jiang_lean_ord");
      vgd_jlx_mu |= (o == 0) ? 65536 : ((o == 1) ? 131072 : 262144);
    }
    // ray_jiang_lean_wrap (read only when named, false): a back chord that leaves the
    // periodic theta wedge continues in the image with the same (r, theta, phi)
    // components, as the periodic seam of the local frame (ScJlx::Wrap; the sweep's feet
    // and the exact halo's marks; bit 256 of vgd_jlx_mu); false: the straight chord past
    // the wall, read at the image cells
    if (vgd_jlx && pin->DoesParameterExist("rad_vet","ray_jiang_lean_wrap") &&
        pin->GetBoolean("rad_vet","ray_jiang_lean_wrap")) {
      vgd_jlx_mu |= 256;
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
    // (bit 4096: the lean ray by default, not named; ScInit may turn it off)
    if (jlx_def) {vgd_jlx_mu |= 4096;}
    if (vgd_jlx) {
      auto b = [&](const int k) {return std::string((vgd_jlx_mu & k) ? "on" : "off");};
      recipe::Log(std::string("<rad_vet>/ray_jiang_lean set (") +
                  (jlx_def ? "default" : "named") + "): lean_mu " + b(1) + ", lean_g " +
                  b(2) + ", launch bound " + ((vgd_jlx_mu & 4) ? "off" : "on") +
                  ", limb " + b(8) + ", turn " + b(16) + ", walk " +
                  std::to_string((vgd_jlx_mu >> 5) & 7) + ", wrap " + b(256) +
                  ", walk_sel " + b(512));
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
      vgd_loc_ord = pin->GetOrAddInteger("rad_vet","ray_local_order",2);
      if (pin->DoesParameterExist("rad_vet","ray_local_mu")) {
        vgd_loc_mu = pin->GetInteger("rad_vet","ray_local_mu");
      }
      // ray_local_ringwin (read only when named, false): the corners' mu read (ray_local_mu
      // >= 1) takes each ring's value once instead of again for the mu slope (same bits)
      if (pin->DoesParameterExist("rad_vet","ray_local_ringwin")) {
        vgd_loc_rw = pin->GetBoolean("rad_vet","ray_local_ringwin");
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
      // ray_local_cons_t3 (read only when named, 2; ray_book_local only): an outward turned
      // reader whose ring's mu cell straddles the turning mu: 0 read as turned only, 1 the lit
      // part from the foot and the turned part, each along its own line at its centre mu,
      // 2 the turned part along the reader's own line (the plain straddling ring's way)
      if (pin->DoesParameterExist("rad_vet","ray_local_cons_t3")) {
        vgd_loc_ct3 = pin->GetInteger("rad_vet","ray_local_cons_t3");
        if (vgd_loc_ct3 < 0 || vgd_loc_ct3 > 2) {bad0 += " ray_local_cons_t3 0, 1 or 2;";}
      }
      // ray_local_chord (read only when named): the closing chord walked through the cells
      // it crosses (ScSegFinish wk: 2 all, 3 turned rays keep the segment, 4 turned rays
      // walk their own column and first lateral cells only)
      // ray_local_table (read only when named): the feet tabulated per theta row (phi-free,
      // bitwise the kernel's own geometry)
      // ray_local_halo = half (read only when named; all): each pass exchanges only its own
      // 63 directions (the inward pass's band serves the outward readers' inward reads
      // where it is as deep, else that shell sends all)
      if (pin->DoesParameterExist("rad_vet","ray_local_halo")) {
        vgd_loc_half = (pin->GetString("rad_vet","ray_local_halo") == "half");
      }
      // ray_local_map = d | k (read only when named; d): the shell kernel's lanes along the
      // directions or along phi; ray_local_lb = 0 | 1 (CUDA launch bounds); same bits
      if (pin->DoesParameterExist("rad_vet","ray_local_map")) {
        vgd_loc_kl = (pin->GetString("rad_vet","ray_local_map") == "k");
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
      // ray_local_direct, ray_local_edge (read only when named; false): same bits
      if (pin->DoesParameterExist("rad_vet","ray_local_turned")) {
        vgd_loc_turn = pin->GetBoolean("rad_vet","ray_local_turned");
      }
      if (pin->DoesParameterExist("rad_vet","ray_local_direct")) {
        vgd_loc_dr = pin->GetBoolean("rad_vet","ray_local_direct");
      }
      if (pin->DoesParameterExist("rad_vet","ray_local_edge")) {
        vgd_loc_ve = pin->GetBoolean("rad_vet","ray_local_edge");
      }
      if (pin->DoesParameterExist("rad_vet","ray_local_lb")) {
        vgd_loc_lb = pin->GetInteger("rad_vet","ray_local_lb");
      }
      if (pin->DoesParameterExist("rad_vet","ray_local_table")) {
        vgd_loc_tab = pin->GetBoolean("rad_vet","ray_local_table");
      }
      if (pin->DoesParameterExist("rad_vet","ray_local_chord")) {
        vgd_loc_wk = pin->GetInteger("rad_vet","ray_local_chord");
      }
      // ray_local_layout = d | k (read only when named; d): vgd_i's slabs with the
      // directions fastest (today's) or phi (k) fastest per (direction, theta row), and
      // the shell kernel's gas from a k-fastest copy of vgd_cs; kt: also the kernel's
      // sin, cos (vgd_trigk) and the time-dependent step's I^n (vgd_tdk) phi-fastest
      // copies; same bits
      if (pin->DoesParameterExist("rad_vet","ray_local_layout")) {
        const std::string lay = pin->GetString("rad_vet","ray_local_layout");
        if (lay != "d" && lay != "k" && lay != "kt") {
          bad0 += " ray_local_layout d, k or kt;";
        }
        vgd_loc_kf = (lay == "k" || lay == "kt");
        vgd_loc_kt = (lay == "kt");
      }
      // ray_local_turned_list (read only when named; false; with ray_local_turned): the
      // turned rays' launch over the (shell, direction) pairs with a turned ray only,
      // lanes along phi; same bits
      if (pin->DoesParameterExist("rad_vet","ray_local_turned_list")) {
        vgd_loc_tl = pin->GetBoolean("rad_vet","ray_local_turned_list");
        if (vgd_loc_tl && !vgd_loc_turn) {
          bad0 += " ray_local_turned_list with ray_local_turned;";
        }
      }
      // ray_local_ring (read only when named, false; true with ray_book_local unless named): the band ring (vet_gd_band_ring's
      // compact shells and full-depth slots) for ray_local's intensities, the outward
      // pass's reads of the inward band saved by marks (ScLocRingMarks); same bits
      if (pin->DoesParameterExist("rad_vet","ray_local_ring")) {
        vgd_loc_ring = pin->GetBoolean("rad_vet","ray_local_ring");
        if (vgd_loc_ring && vgd_loc_cons && vgd_loc_ct3 == 1) {
          // (the marks follow the reader's own lines: t3 1's turned part is off them)
          bad0 += " ray_local_ring with ray_local_cons_t3 0 or 2;";
        }
        if (vgd_loc_ring && vgd_loc_turn) {
          bad0 += " ray_local_ring without ray_local_turned (one launch over every shell);";
        }
      }
      // ray_book_local (read only when named, false; with rad_vet/ray_book): the books in
      // the local frame (rays/sc_book_loc.inc); ray_book_local_way (true): a share's way
      // from its corner cell to the foot's booked (false: taken at the foot's cell);
      // ray_book_local_lb (4): CUDA/HIP blocks of 256 per SM, 2, 4 or 0 (none)
      if (pin->DoesParameterExist("rad_vet","ray_book_local")) {
        vgd_bkloc = pin->GetBoolean("rad_vet","ray_book_local");
      }
      // ray_book_local_cshare (false): the plain rays' foot corners made once per (row,
      // direction, phi column) and shared by the two readers whose stencils hold them
      // ray_book_local_fuse (false): a shell's readers give their light in their own
      // launch (Give after Read in each thread; it books the reader's own shell only)
      if (pin->DoesParameterExist("rad_vet","ray_book_local_fuse")) {
        vgd_bkfu = pin->GetBoolean("rad_vet","ray_book_local_fuse");
      }
      // ray_book_local_jown (true with ray_book_local unless named, BookLocalDefaults): the books' J by labels from the pieces in each line's
      // reader's own shell (and the coverage the same): the pieces below the reader carry
      // the reader's ring light, remapped for the reader's radius
      if (pin->DoesParameterExist("rad_vet","ray_book_local_jown")) {
        vgd_bkjo = pin->GetBoolean("rad_vet","ray_book_local_jown");
      }
      // (ray_book_local_blend: removed, rejected on accuracy; its off code cost 1.8 %)
      if (pin->DoesParameterExist("rad_vet","ray_book_local_blend")) {
        bad0 += " ray_book_local_blend was removed;";
      }
      if (pin->DoesParameterExist("rad_vet","ray_book_local_cshare")) {
        vgd_bkcs = pin->GetBoolean("rad_vet","ray_book_local_cshare");
      }
      if (pin->DoesParameterExist("rad_vet","ray_book_local_way")) {
        vgd_bkway = pin->GetBoolean("rad_vet","ray_book_local_way");
      }
      if (pin->DoesParameterExist("rad_vet","ray_book_local_lb")) {
        vgd_bklb = pin->GetInteger("rad_vet","ray_book_local_lb");
        if (vgd_bklb != 0 && vgd_bklb != 2 && vgd_bklb != 4) {
          bad0 += " ray_book_local_lb 0, 2 or 4;";
        }
      }
      // ray_book_local_lbw (read only when named; ray_book_local_lb): the split's walk
      // kernel's own launch bound (the feet kernel keeps ray_book_local_lb)
      vgd_bklbw = vgd_bklb;
      if (pin->DoesParameterExist("rad_vet","ray_book_local_lbw")) {
        vgd_bklbw = pin->GetInteger("rad_vet","ray_book_local_lbw");
        if (vgd_bklbw != 0 && vgd_bklbw != 2 && vgd_bklbw != 4) {
          bad0 += " ray_book_local_lbw 0, 2 or 4;";
        }
      }
      // ray_book_local_lbc (read only when named, 0: none): the cshare pre-pass's launch
      // bound, 0, 2 or 4
      if (pin->DoesParameterExist("rad_vet","ray_book_local_lbc")) {
        vgd_bklbc = pin->GetInteger("rad_vet","ray_book_local_lbc");
        if (vgd_bklbc != 0 && vgd_bklbc != 2 && vgd_bklbc != 4) {
          bad0 += " ray_book_local_lbc 0, 2 or 4;";
        }
      }
      // ray_book_local_kf (read only when named, false): the books' and their gas's band
      // cells numbered phi fastest (jj c3 + kk; ScBkIx), same bits
      if (pin->DoesParameterExist("rad_vet","ray_book_local_kf")) {
        vgd_bkkf = pin->GetBoolean("rad_vet","ray_book_local_kf");
        if (vgd_bkkf && !vgd_bkloc) {bad0 += " ray_book_local_kf with ray_book_local;";}
      }
      // (ray_book_local_table: on with ray_book_local unless named false; the walker's
      // own roots gave other bits on other layouts on the GPU, band_past_block 2.9e-12)
      vgd_bktab = vgd_bkloc;
      if (pin->DoesParameterExist("rad_vet","ray_book_local_table")) {
        vgd_bktab = pin->GetBoolean("rad_vet","ray_book_local_table");
      }
      // ray_book_local_tlab (true with ray_book_local unless named; with ray_book_local_table): each
      // piece's direction label recorded in the walk table (ScBkLLab once per table, not
      // per walk; the same labels, the same bits)
      if (pin->DoesParameterExist("rad_vet","ray_book_local_tlab")) {
        vgd_bktlab = pin->GetBoolean("rad_vet","ray_book_local_tlab");
        if (vgd_bktlab && !vgd_bktab) {bad0 += " ray_book_local_tlab with ray_book_local_table;";}
      }
      if (pin->DoesParameterExist("rad_vet","ray_book_local_split")) {
        vgd_bksplit = pin->GetBoolean("rad_vet","ray_book_local_split");
        if (vgd_bksplit && !vgd_bktab) {bad0 += " ray_book_local_split with ray_book_local_table;";}
        if (vgd_bksplit && vgd_bkfu) {bad0 += " no ray_book_local_fuse with ray_book_local_split;";}
      }
      if (pin->DoesParameterExist("rad_vet","ray_book_local_diag")) {
        vgd_bkdiag = pin->GetBoolean("rad_vet","ray_book_local_diag");
      }
      if (vgd_bkloc && vgd_loc_turn) {bad0 += " no ray_local_turned with ray_book_local;";}
      // ray_jiang (read only when named, false; rays/sc_ja_sweep.cpp, sc_jang.cpp): each
      // direction held at its local (mu, psi) index along the fixed-local characteristic
      // (the rhumb line: every foot on the upwind shell, one spatial read of the same
      // index), the curvature as Jiang's (2021) conservative angular flux between the
      // cell's directions (pass B, first-order upwind, one pass in increasing mu); off:
      // ray_local's kernels, unchanged
      if (pin->DoesParameterExist("rad_vet","ray_jiang")) {
        vgd_ja = pin->GetBoolean("rad_vet","ray_jiang");
      }
      // ray_jiang_lin (read only when named, true): the cell's angular gain taken linear
      // along the path, from its value at the foot (the same neighbours read at d's foot)
      // to the reader's (false: held at the reader's value)
      if (vgd_ja && pin->DoesParameterExist("rad_vet","ray_jiang_lin")) {
        vgd_ja_lin = pin->GetBoolean("rad_vet","ray_jiang_lin");
      }
      // ray_jiang_foot = line | rhumb (read only when named, line): the straight chord back
      // to the upwind shell (ScRayChord, a turned ray reading d's mirror in its own shell),
      // or the rhumb line (constant local heading; every foot on the upwind shell)
      if (vgd_ja && pin->DoesParameterExist("rad_vet","ray_jiang_foot")) {
        const std::string ft = pin->GetString("rad_vet","ray_jiang_foot");
        if (ft != "line" && ft != "rhumb" && ft != "cell") {
          bad0 += " ray_jiang_foot line, rhumb or cell;";
        }
        vgd_ja_foot = (ft == "rhumb") ? 1 : ((ft == "cell") ? 2 : 0);
      }
      // ray_jiang_cell_mu (read only when named, 2: none): with foot = cell, the rings with
      // |mu| at or above it take the line foot (the near-radial rings)
      if (vgd_ja && pin->DoesParameterExist("rad_vet","ray_jiang_cell_mu")) {
        vgd_ja_cmu = pin->GetReal("rad_vet","ray_jiang_cell_mu");
      }
      // ray_jiang_ang = imp | exp (read only when named, imp): the angular exchange
      // implicit in the cell (pass B, the chain in increasing mu) or explicit along the
      // path from the neighbours' light at the foot (pass A alone)
      if (vgd_ja && pin->DoesParameterExist("rad_vet","ray_jiang_ang")) {
        const std::string an = pin->GetString("rad_vet","ray_jiang_ang");
        if (an != "imp" && an != "exp") {bad0 += " ray_jiang_ang imp or exp;";}
        vgd_ja_ang = (an == "exp") ? 1 : 0;
      }
      // ray_jiang_lb (read only when named, 0): pass A's CUDA launch bound (blocks of 256
      // per SM: 0 none, 1, 2); the same arithmetic
      if (vgd_ja && pin->DoesParameterExist("rad_vet","ray_jiang_lb")) {
        vgd_ja_lb = pin->GetInteger("rad_vet","ray_jiang_lb");
        if (vgd_ja_lb < 0 || vgd_ja_lb > 2) {bad0 += " ray_jiang_lb 0, 1 or 2;";}
      }
      // (ray_local_table under ray_jiang: pass A's line feet from a table made once,
      // rays/sc_ja_sweep.cpp; the same arithmetic)
      if (vgd_ja) {
        if (vgd_bkloc) {bad0 += " ray_jiang without ray_book_local (not built yet);";}
        if (vgd_loc_turn || vgd_loc_tl || vgd_loc_mu != 0 || vgd_loc_cons ||
            vgd_loc_kf || vgd_loc_kt || vgd_loc_kl || vgd_loc_wk != 0 || vgd_loc_dr ||
            vgd_loc_ve || vgd_loc_lb != 0 || vgd_loc_rw) {
          bad0 += " ray_jiang with none of ray_local_turned, _turned_list, _mu, _cons,"
                  " _layout, _map, _chord, _direct, _edge, _lb, _ringwin;";
        }
      }
      const auto *pm = ppack->pmesh;
      if (vgd_bkloc && pm->use_cubed_sphere) {bad0 += " ray_book_local not on the cubed sphere yet;";}
      if (vgd_ja && pm->use_cubed_sphere) {bad0 += " ray_jiang not on the cubed sphere yet;";}
      std::string bad = bad0;
      if (!(pm->use_spherical_polar || pm->use_cubed_sphere) || !pm->three_d) {
        bad += " a 3-D spherical polar or cubed-sphere mesh;";
      }
      if (pm->use_polar_boundary) {bad += " no poles (use_polar_boundary);";}
      if (vgd_loc_ord != 1 && vgd_loc_ord != 2) {bad += " ray_local_order 1 or 2;";}
      if (vgd_loc_mu < 0 || vgd_loc_mu > 3) {bad += " ray_local_mu 0 .. 3;";}
      if (vgd_loc_wk != 0 && (vgd_loc_wk < 2 || vgd_loc_wk > 4)) {bad += " ray_local_chord 0, 2, 3 or 4;";}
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
    // vet_gd_wall_flux = true | false (read only when named): where a wall's image turns
    // the directions, weights that bring the light leaving by it back (ScWallWeights),
    // or the 3 nearest directions alone
    if (vgd_on && pin->DoesParameterExist("rad_vet","vet_gd_wall_flux")) {
      vgd_wfx = pin->GetBoolean("rad_vet","vet_gd_wall_flux");
    }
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
