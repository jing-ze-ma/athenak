//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_params.cpp
//! \brief keys of the scheme (called by the constructor in rad_vet.cpp), and the checks
//! of the keys an input names.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <limits>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "hydro/hydro.hpp"
#include "mhd/mhd.hpp"
#include "hydro/hydro_mergelat.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "utils/recipe.hpp"
#include "utils/repro_sum.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CheckKeys
//! \brief the removed <rad_vet> / <time> / <hydro> / <mhd> / <mesh> / <problem> keys:
//! FATAL where an input or the command line names one.  A restart file's embedded
//! input (GetOrAdd recorded the defaults of the run that wrote it) may name a removed
//! key at its old default (the "=v" value, or rdef's old mesh-dependent default):
//! ignored with one line; at another value FATAL

void RadiationVet::CheckKeys(ParameterInput *pin) {
  // block/key (* ends a prefix), first match: nullptr read, "=v" the one value decks of
  // this code still name (accepted, no effect), "" removed
  static const char *tab[][2] = {
    {"rad_vet/t2_stage_pos", ""},
    {"rad_vet/implicit_bc_advect", ""}, {"rad_vet/implicit_flux_x1min_mod_*", ""},
    {"rad_vet/implicit_flux_x1min_ramp_*", ""},
    {"rad_vet/implicit_flux_x1min_table*", ""}, {"rad_vet/implicit_bc_*", nullptr},
    {"rad_vet/implicit_flux_x1m*", nullptr}, {"rad_vet/implicit_ebath_x1m*", nullptr},
    {"rad_vet/implicit_beam*", nullptr}, {"rad_vet/implicit_cfl", nullptr},
    {"rad_vet/implicit_resid_fatal", "=0.01"}, {"rad_vet/vet_gd_ls", ""},
    {"rad_vet/marshak_q", "=0.5"}, {"rad_vet/newton_conv_kappa", "=1"},
    {"rad_vet/steady_dtfac", "=1e6"}, {"rad_vet/vet_gd_band_exact", "=true"},
    {"rad_vet/vet_gd_cs_band_remote", ""}, {"rad_vet/dbg_reject_at", "=2"},
    {"rad_vet/hrflux_rays_td_init", nullptr}, {"rad_vet/rays_td_init", nullptr},
    {"rad_vet/dbg_inf", nullptr},
    {"rad_vet/dbg_reject*", nullptr}, {"rad_vet/dbg_cone_state", nullptr},
    {"rad_vet/dbg_rst_sums", nullptr}, {"rad_vet/dbg_poison", nullptr},
    {"rad_vet/dbg_fvc_wire", nullptr},
    {"rad_vet/dbg_band_margin", nullptr}, {"rad_vet/dbg_lay_book", nullptr},
    {"rad_vet/dbg_trk_edge", nullptr},
    {"rad_vet/dbg_trk_node", nullptr},
    {"rad_vet/dbg_gas_*", nullptr}, {"rad_vet/lz_ledger*", nullptr},
    {"rad_vet/transport", "=implicit"}, {"rad_vet/closure", "=sc"},
    {"rad_vet/rst_version", "=1"}, {"rad_vet/lz_return", "=none"},
    {"rad_vet/floorcap_lz_spin", ""},
    {"rad_vet/newton_conv", "=budget"}, {"rad_vet/clean_stag_kpat", "=false"},
    {"rad_vet/clean_stag_fwb", "=false"}, {"rad_vet/clean_stag_fwb_ring", "=false"},
    {"rad_vet/cs_cross_mono", "=true"}, {"rad_vet/report_newton_fb", "=false"},
    {"rad_vet/time2_pred_cap", "=0.5"}, {"rad_vet/time2_stage_local_be", "=false"},
    {"rad_vet/time2_start", "=be"}, {"rad_vet/time2_vstage", "=true"},
    {"rad_vet/vet_col_lat_taucut", "=30"}, {"rad_vet/vet_gd_symref", "=none"},
    {"rad_vet/vet_gd_twin", "=false"}, {"rad_vet/vet_gd_twin_det", "=true"},
    {"rad_vet/vet_gd_twin_fuse", "=false"}, {"rad_vet/vet_gd_twin_lowmem", "=true"},
    {"rad_vet/vet_gd_twin_state", "=mean"}, {"rad_vet/vet_gd_twin_weight", "=none"},
    {"time/dt_retry_fac_t2", "=0.9"}, {"time/dt_retry_t2_be", "=0"},
    {"rad_vet/implicit_*", ""}, {"rad_vet/time2_*", ""}, {"rad_vet/clean_*", ""},
    {"rad_vet/hrflux*", ""}, {"rad_vet/csc*", ""}, {"rad_vet/vet_col_*", ""},
    {"rad_vet/vet_mb_*", ""}, {"rad_vet/zalesak_*", ""}, {"rad_vet/dbg_*", ""},
    {"rad_vet/rsla_*", ""}, {"rad_vet/nda_*", ""}, {"rad_vet/flux_cone*", ""},
    {"rad_vet/lz_*", ""}, {"rad_vet/vet_gd_twin*", ""}, {"rad_vet/vet_gd_symref*", ""},
    {"rad_vet/vet_gd_beam*", ""}, {"rad_vet/vet_gd_hr_*", ""},
    {"rad_vet/vet_gd_upwind*", ""}, {"rad_vet/vet_gd_rotate_slope*", ""},
    {"rad_vet/vet_rotate_avg_ema_d*", ""}, {"rad_vet/vet_rotate_avg_ema_l*", ""},
    {"rad_vet/vet_rotate_avg_ema_t*", ""}, {"rad_vet/vet_rotate_avg_ema", "=0"},
    {"rad_vet/vet_rotate_avg_ema*", ""},
    {"rad_vet/ring", "=off"}, {"rad_vet/ring_fuse", "=true"},
    {"rad_vet/vet_rotate_advance", ""},
    {"rad_vet/vet_gd_rotate_xfade*", ""}, {"rad_vet/vet_dump*", ""},
    {"rad_vet/polar_ring_avg*", ""}, {"rad_vet/sp_face_sync*", ""},
    {"rad_vet/cs_vertex_mono*", ""}, {"rad_vet/ic_rad*", ""}, {"rad_vet/opac_abs_*", ""},
    {"time/dt_retry_max", ""}, {"time/dt_retry_t2be_now", ""},
    {"rad_vet/advect_split", ""}, {"rad_vet/be_legacy", ""},
    {"rad_vet/cone_residual", ""}, {"rad_vet/thick_flux", ""}, {"rad_vet/ap_form", ""},
    {"rad_vet/reconstruct", ""}, {"rad_vet/split_vel", ""}, {"rad_vet/source_form", ""},
    {"rad_vet/f_source", ""}, {"rad_vet/scheme", ""}, {"rad_vet/fwb_line", ""},
    {"rad_vet/doppler_face", ""}, {"rad_vet/vet_gd_rotate_stretch", ""},
    {"rad_vet/vet_gd_rotate_align", ""}, {"rad_vet/vet_gd_rotate_t0", ""},
    {"rad_vet/vet_gd_rotate_xfade_m", ""}, {"rad_vet/vet_gd_rotate_every", ""},
    {"rad_vet/vet_rotate_avg", ""}, {"rad_vet/vet_rotate_avg_weight", ""},
    {"rad_vet/vet_rotate_avg_ema_change", ""},
    {"rad_vet/vet_rotate_avg_ema_change_j", ""}, {"rad_vet/vet_gd_halo_compact", ""},
    {"rad_vet/vet_interp", ""}, {"rad_vet/vet_seg*", ""},
    {"rad_vet/vet_scatter_form", ""}, {"rad_vet/vet_scatter_j", ""},
    {"rad_vet/vet_source*", ""}, {"rad_vet/vet_tensor", ""},
    {"rad_vet/vet_sc_kernel", ""}, {"rad_vet/vet_sc_every", ""},
    {"rad_vet/restart_pack_per_mb", ""}, {"rad_vet/cs_seam_avg", ""},
    {"rad_vet/coupling_split", ""}, {"rad_vet/cfl_rad", ""}, {"rad_vet/subcycle", ""},
    {"rad_vet/vet_gd_async", ""}, {"rad_vet/vet_gd_smooth", ""},
    {"rad_vet/vet_gd_halo_cache_mb", ""}, {"rad_vet/vet_gd_mms", ""},
    {"rad_vet/vet_every", ""}, {"rad_vet/vet_gd_replace", ""},
    {"rad_vet/vet_gd_tangential", ""}, {"rad_vet/doppler_vel_dbg", ""},
    {"rad_vet/vet_milne", ""}, {"rad_vet/vet_path", ""},
    {"rad_vet/vet_gd_shell_list", ""}, {"rad_vet/vet_gd_cs_xgroups", ""},
    {"rad_vet/vet_gd_band_ring_inward", ""}, {"rad_vet/vet_gd_reach", ""},
    {"rad_vet/chat_over_c", ""}, {"rad_vet/scaled_prefactor", ""},
    {"rad_vet/vet_axis", ""}, {"rad_vet/floorcap_mesh_vol", ""},
    {"rad_vet/newton_closure_budget", ""}, {"rad_vet/newton_maxnorm", ""},
    {"rad_vet/vet_gd_wall_interp", ""}, {"rad_vet/vet_gd_wall_sym", ""},
    {"rad_vet/vet_gd_theta_seam_sym", ""}, {"rad_vet/closure_consistency", ""},
    {"rad_vet/closure_sphere_radius", ""}, {"rad_vet/update_mcap", ""},
    {"rad_vet/update_exchange_local", ""}, {"rad_vet/update_floor_diag", ""},
    {"rad_vet/face_ray_tau", ""}, {"rad_vet/face_thin", ""}, {"rad_vet/ray_cut", ""},
    {"rad_vet/ray_cut_wait", "=10"}, {"rad_vet/ray_cut_step", "=8"},
    {"rad_vet/solver_sweep", ""}, {"rad_vet/wb_level_bins", ""}, {"rad_vet/vet_bc_*", ""},
    {"rad_vet/vet_gd_inner", ""}, {"rad_vet/vet_gd", ""}, {"rad_vet/gas_opac_passes", ""},
    {"rad_vet/force_reference_work_stiff", ""}, {"rad_vet/vet_gd_allow_clamp", ""},
    {"rad_vet/face_closure", ""}, {"rad_vet/face_average", ""},
    {"rad_vet/face_opacity_x1", ""}, {"rad_vet/face_pressure_lat", ""},
    {"rad_vet/ray_foot*", ""}, {"rad_vet/flux_balance_lat", ""},
    {"rad_vet/closure_c1_line", ""}, {"rad_vet/closure_form", ""},
    {"rad_vet/face_xdonor_freeze", ""},
    {"rad_vet/vet_gd_corner_foot", "=false"},
    {"hydro/dfloor_flux_pass", "=true"}, {"mhd/dfloor_flux_pass", "=true"},
    {"hydro/ausm_mcut", "=1e-13"}, {"hydro/ausm_mcut_p", "=1"}, {"hydro/dt_report", "=0"},
    {"hydro/floor_tracer_fmax", "=0.01"}, {"hydro/floor_tracer_margin", "=2"},
    {"hydro/rad_signal_speed_inertia", "=false"}, {"hydro/split_bval_fast", "=true"},
    {"hydro/vceil_phi", "=true"}, {"hydro/wb_weight", "=true"},
    {"hydro/wb_w_eta", "=1e-4"}, {"hydro/wb_w_m0", "=0.2"}, {"hydro/wb_w_m1", "=0.5"},
    {"hydro/wb_w_r0", "=0.1"}, {"hydro/wb_w_r1", "=0.3"}, {"mhd/dt_report", "=0"},
    {"mhd/floor_tracer_fmax", "=0.01"}, {"mhd/floor_tracer_margin", "=2"},
    {"mhd/rad_signal_speed_inertia", "=false"}, {"mhd/split_bval_fast", "=true"},
    {"mhd/wb_weight", "=true"}, {"mhd/wb_w_eta", "=1e-4"}, {"mhd/wb_w_m0", "=0.2"},
    {"mhd/wb_w_m1", "=0.5"}, {"mhd/wb_w_r0", "=0.1"}, {"mhd/wb_w_r1", "=0.3"},
    {"mesh/polar_ring_avg_filter", "=average"},
    {"problem/star_bc_hse_flux", "=face"}, {"problem/star_bc_hse_gmax", "=0.9"},
    {"problem/star_bc_hse_tgrad", "=false"}, {"problem/star_gm_live_every", "=1"},
    {"problem/star_ic_flux_cap", "=false"}, {"problem/star_mhd_beta", "=1e5"},
    {"problem/star_wind_ic", "=false"}, {"problem/star_wind_beta", "=1"},
    {"problem/star_wind_v0", "=1e6"}, {"problem/star_wind_mdot", ""},
    {"problem/star_wind_r0", ""}, {"problem/star_wind_vinf", ""},
    {"rad_vet/advect_pressure", "=cross"}, {"rad_vet/advect_rest_cap", "=true"},
    {"rad_vet/mixed_foot_sphere", ""}, {"rad_vet/mixed_foot_surface", ""},
    {"rad_vet/pdv_implicit", "=true"}, {"rad_vet/ray_src_relax", "=false"},
    {"rad_vet/vet_gd_band_global", ""}, {"rad_vet/vet_gd_foot_list", "=true"},
    {"rad_vet/vet_gd_rotate_axis", ""}, {"rad_vet/vet_x1_periodic", ""},
    {"rad_vet/vet_x1_periodic_inflow", "=source"},
    {"time/dt_retry_audit", "=false"}, {"time/dt_retry_force_cycle2", "=-1"},
    {"time/dt_retry_poison_cells", ""}, {"time/dt_retry_poison_n", ""},
    {"time/dt_retry_views_add", ""},
    {"rad_vet/ray_jiang", ""}, {"rad_vet/ray_jiang_ang", ""},
    {"rad_vet/ray_jiang_cell_mu", ""}, {"rad_vet/ray_jiang_foot", ""},
    {"rad_vet/ray_jiang_lb", ""}, {"rad_vet/ray_jiang_lin", ""},
    {"rad_vet/ray_local_chord", ""}, {"rad_vet/ray_local_direct", ""},
    {"rad_vet/ray_local_edge", ""}, {"rad_vet/ray_local_halo", ""},
    {"rad_vet/ray_local_layout", ""}, {"rad_vet/ray_local_lb", ""},
    {"rad_vet/ray_local_ringwin", ""}, {"rad_vet/ray_local_turned", ""},
    {"rad_vet/ray_local_turned_list", ""}, {"rad_vet/ray_local_order", "=2"},
    {"rad_vet/ray_local_map", "=k"}, {"rad_vet/ray_local_cons_t3", "=2"},
    {"rad_vet/ray_book_rest", "=true"}, {"rad_vet/ray_book_srcw", "=true"},
    {"rad_vet/ray_book_vd", "=2"}, {"rad_vet/ray_book_jc", "=2"},
    {"rad_vet/ray_book_wall", ""}, {"rad_vet/ray_book_wall_scale", ""},
    {"rad_vet/ray_book_face_stress", ""}, {"rad_vet/ray_book_exact", ""},
    {"rad_vet/ray_book_foot", ""}, {"rad_vet/ray_book_foot_source", ""},
    {"rad_vet/ray_book_net", ""}, {"rad_vet/ray_book_hybrid", ""},
    {"rad_vet/ray_book_order", ""}, {"rad_vet/ray_book_geo", ""},
    {"rad_vet/ray_book_local_table", "=true"}, {"rad_vet/ray_book_local_split", "=true"},
    {"rad_vet/ray_book_local_way", "=true"}, {"rad_vet/ray_book_local_lb", "=4"},
    {"rad_vet/ray_book_local_cshare", ""}, {"rad_vet/ray_book_local_diag", ""},
    {"rad_vet/ray_book_local_fuse", ""}, {"rad_vet/ray_book_local_kf", ""},
    {"rad_vet/ray_book_local_lbc", ""}, {"rad_vet/ray_book_local_lbw", ""},
    {"rad_vet/ray_book_local_vfcache", ""}, {"rad_vet/ray_book_local_blend", ""},
    {"rad_vet/face_rays_thin", ""}, {"rad_vet/face_thick_depth", ""},
    {"rad_vet/cell_hole_fill", ""}, {"rad_vet/closure_fsc_persist", ""},
    {"rad_vet/ray_source", "=iterate"}, {"rad_vet/ray_walk", "=false"},
    {"rad_vet/moving_order2", "=true"}, {"rad_vet/closure_line_reach", "=2"},
    {"rad_vet/closure_line_scope", "=2"}, {"rad_vet/closure_w_beta", "=iterate"},
    {"rad_vet/face_force", "=rays"}, {"rad_vet/face_flux_bound", "=branch"},
    {"rad_vet/advect_cross_face", "=true"}, {"rad_vet/advect_cross_share", "=face"},
    {"rad_vet/cs_radial_area", "=cell"}, {"rad_vet/face_flux_share", "=flux"},
    {"rad_vet/newton_dm_start", "=slope"}, {"rad_vet/newton_first_norm", "=budget"},
    {"rad_vet/closure_builds", "=1"}, {"rad_vet/closure_one", "=late"},
    {"rad_vet/vet_gd_wall_flux", "=true"},
    {"problem/star_top_diag_rmin", ""}, {"problem/star_top_diag_rmax", ""},
    {"rad_vet/ray_jiang_lean_mu", "=1"}, {"rad_vet/ray_jiang_lean_g", "=true"},
    {"rad_vet/ray_jiang_lean_lb", "=1"} };
  // the old defaults of removed keys a restart file records whose default was not one
  // value (GetOrAdd* by the mesh): what a restart file of the last codes that read them
  // (prod2r3, prod2r7) holds unless its deck named another value
  Mesh *pmc = pmy_pack->pmesh;
  const bool cs = pmc->use_cubed_sphere && !pmc->use_spherical_polar;
  const std::string rdef[][2] = {{"rad_vet/mixed_foot_sphere", cs ? "4" : "0"},
                                 {"rad_vet/mixed_foot_surface", cs ? "true" : "false"} };
  for (InputBlock &ib : pin->block) {
    const std::string &bn = ib.block_name;
    if (bn != "rad_vet" && bn != "time" && bn != "hydro" && bn != "mhd" && bn != "mesh" &&
        bn != "problem") continue;
    for (InputLine &ln : ib.line) {
      const std::string k = ib.block_name + "/" + ln.param_name;
      for (const auto &t : tab) {
        const std::string p(t[0]);
        const size_t n = p.size() - (p.back() == '*');
        if (k.compare(0, n, p, 0, n) != 0 || (n == p.size() && k.size() != n)) continue;
        if (t[1] == nullptr) break;
        const bool rst = (ln.origin == ParameterInput::kOriginRestart);
        std::string old = (t[1][0] == '=') ? std::string(t[1] + 1) : std::string();
        for (const auto &r : rdef) {
          if (r[0] == k) old = r[1];
        }
        const bool at_old = !old.empty() &&
                            ParameterInput::SameValue(ln.param_value, old);
        if (rst && at_old) {   // (a restart file's recorded default: no effect)
          if (global_variable::my_rank == 0) {
            std::cout << "CLEAN WARNING restart: <" << k << "> = " << ln.param_value
                      << " from the restart file: a removed key at its old default, "
                      << "ignored" << std::endl;
          }
        } else if (t[1][0] != '=' || !at_old) {
          RadVetFatal("<" + k + "> = " + ln.param_value + ": the key was removed; remove "
                      "it from the input" + (rst ? " (from the restart file: not its old "
                      "default, the restarted run would differ: start fresh)" : ""));
        }
        ln.accessed = true;
        break;
      }
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BookLocalDefaults(ParameterInput *pin)
//! \brief ray_book_local's candidate set: with rad_vet/ray_local and rad_vet/ray_book_local
//! named true, ray_book_local_jown, ray_book_face_f, ray_local_cons, ray_book_local_tlab
//! and ray_local_ring are true unless named.  Each is added to the deck (GetOrAdd: the
//! parameter dump and a restart file name it) where it is legal, else false (cons needs
//! ray_local_mu = 3).  One line with the effective values.  Without ray_book_local nothing
//! is read or added

void RadiationVet::BookLocalDefaults(ParameterInput *pin) {
  auto on = [&](const char *k) {
    return pin->DoesParameterExist("rad_vet",k) && pin->GetBoolean("rad_vet",k);
  };
  if (!on("ray_local") || !on("ray_book_local")) return;
  auto named = [&](const char *k) {return pin->DoesParameterExist("rad_vet",k);};
  const int mu = named("ray_local_mu") ? pin->GetInteger("rad_vet","ray_local_mu") : 0;
  auto def = [&](const char *k, const bool legal) {
    return named(k) ? pin->GetBoolean("rad_vet",k)
                    : (legal && pin->GetOrAddBoolean("rad_vet",k,true));
  };
  const bool jo = def("ray_book_local_jown", true);
  const bool ff = def("ray_book_face_f", true);
  const bool cs = def("ray_local_cons", mu == 3);
  const bool tl = def("ray_book_local_tlab", true);
  const bool rg = def("ray_local_ring", true);
  auto b = [](const bool v) {return std::string(v ? "true" : "false");};
  recipe::Log("<rad_vet>/ray_book_local candidate set (default true with ray_book_local "
              "unless named): ray_book_local_jown = " + b(jo) + ", ray_book_face_f = " +
              b(ff) + ", ray_local_cons = " + b(cs) + ", ray_book_local_tlab = " + b(tl) +
              ", ray_local_ring = " + b(rg));
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ReadSchemeKeys
//! \brief keys of the implicit scheme

void RadiationVet::ReadSchemeKeys(ParameterInput *pin) {
  // keys of the clean solve (rad_vet_tasks.cpp)
  {
    CheckKeys(pin);
    BookLocalDefaults(pin);
    // closure_w_c0/c1: thin share w = smoothstep((g - c0)/(c1 - c0)), g = max(|H|/J,
    // eps C1/1.5), eps = 1 - (1 - min(kappa_P/chi, 1))(1 - exp(-chi V/A_f)): upwind
    // streaming where the field is anisotropic, not merely non-local
    cln_c0 = pin->GetOrAddReal("rad_vet","closure_w_c0",0.3);
    cln_c1 = pin->GetOrAddReal("rad_vet","closure_w_c1",0.6);
    // advect_face (default hydro): the normal velocity that carries E through
    // a face: hydro the mass flux's (FaceSlip); mean the two cells'.  Without <hydro> or
    // <mhd> there is no gas velocity: mean
    {
      const bool gas = (pmy_pack->phydro != nullptr || pmy_pack->pmhd != nullptr);
      const std::string af = pin->GetOrAddString("rad_vet","advect_face",
                                                 gas ? "hydro" : "mean");
      if (af != "mean" && af != "hydro") {
        RadVetFatal("<rad_vet>/advect_face = mean | hydro");
      }
      if (af == "hydro") {
        // every non-relativistic solver, integrator and mesh rad_vet runs on (rad_vet
        // itself stops on SMR and relativistic coordinates)
        Mesh *pm = pmy_pack->pmesh;
        hydro::Hydro *ph = pmy_pack->phydro;
        mhd::MHD *pb = pmy_pack->pmhd;
        if (pb == nullptr && ph == nullptr) {
          RadVetFatal("<rad_vet>/advect_face = hydro needs <hydro> or <mhd>");
        }
        auto &id = pm->mb_indcs;
        const int nmb = pmy_pack->nmb_thispack, n1 = id.nx1 + 2*id.ng;
        const int n2 = pm->multi_d ? id.nx2 + 2*id.ng : 1;
        const int n3 = pm->three_d ? id.nx3 + 2*id.ng : 1;
        RV_REALLOC(cln_slip, nmb, 3, n3, n2, n1);
        Kokkos::realloc((pb != nullptr) ? pb->rhof : ph->rhof, nmb, 3, n3, n2, n1);
      }
    }
    // advect_light (default gas, user 12-23): the E that this velocity carries, mean the
    // two cells', gas the upwind cell's reconstruction (AdvectLight)
    {
      const std::string al = pin->GetOrAddString("rad_vet","advect_light","gas");
      if (al != "mean" && al != "gas") {
        RadVetFatal("<rad_vet>/advect_light = mean | gas");
      }
      cln_alg = (al == "gas");
      // (a slope needs two cells, one of merged lateral groups one more than their width)
      if (cln_alg) {
        cln_edep = MlatSolve() ? std::max(2, std::min(pmy_pack->phydro->pmlat->fbig + 1,
                                                      pmy_pack->pmesh->mb_indcs.ng)) : 2;
      }
      if (cln_alg && cln_slip.size() > 0) {
        RV_REALLOC(cln_sfo, cln_slip.extent_int(0), cln_slip.extent_int(2),
                   cln_slip.extent_int(3), cln_slip.extent_int(4));
      }
    }
    cln_tol = pin->GetOrAddReal("rad_vet","solver_tol",1.0e-10);
    // newton_maxit, solver_maxit, newton_conv_max; a linear solve at solver_maxit leaves
    // its iterate to the next pass
    cln_maxnl = pin->GetOrAddInteger("rad_vet","newton_maxit",200);
    cln_maxit = pin->GetOrAddInteger("rad_vet","solver_maxit",200);
    // newton_conv_max: the cap is also for symmetry (iterates settled only to the time
    // error leave a mirror asymmetry that a lateral mode grows)
    // second order in time where gas moves fast: the rays take the state after the second
    // pass and one more pass follows, and the reference force's work is paid at each
    // solve's own time (fref_wstage).  newton_conv_max 1e-9: at 1e-7, of a cell's energy
    // budget, E itself was ten times further off than the step's time error
    cln_bmax = pin->GetOrAddReal("rad_vet","newton_conv_max",1.0e-9);
    cln_tol_nl = pin->GetOrAddReal("rad_vet","newton_tol",1.0e-11);
    // phi_rows (read only when named): the state takes the face fluxes of the rows just
    // solved.  Evaluated anew after the pass (velocity, sources and cross flux of the new
    // iterate) they differ from the rows' by the lag times c h/dx, all of it put into the
    // cell's E (1e-3 of E where the passes had settled to 1e-7)
    if (pin->DoesParameterExist("rad_vet","phi_rows")) {
      cln_phirk = pin->GetBoolean("rad_vet","phi_rows");
    }
    // newton_acc > 0 (read only when named): the relative error of E and T a stage's
    // solve may leave, in place of newton_conv_max.  That one is a change over the row's
    // gross terms, h c kappa (E + a T^4) included: they cancel in opaque cells, where it
    // allows an error of E larger by h c kappa.  The rows with T eliminated, A E = B, are an
    // M-matrix with B > 0: residuals |r| <= t B leave |dE| <= A^-1 |r| <= t E
    if (pin->DoesParameterExist("rad_vet","newton_acc")) {
      cln_acc = pin->GetReal("rad_vet","newton_acc");
    }
    // face_surface (read only when named): an opaque cell shines into thin gas from its
    // surface, not from its centre (SurfaceFace)
    auto named = [&](const char *key) {return pin->DoesParameterExist("rad_vet",key);};
    if (named("face_surface")) cln_fsf = pin->GetBoolean("rad_vet","face_surface");
    // ray_gas_root (read only when named; default true): the rays' gas-radiation exchange
    // from the root of the gas row at the rays' own E0, flux and opacities (VetRaySource)
    if (named("ray_gas_root")) ray_groot = pin->GetBoolean("rad_vet","ray_gas_root");
    // face_donor_both (read only when named): the rays' face flux by depth takes both
    // cells as donors, each by its half range: no jump where the net flux changes sign
    if (named("face_donor_both")) cln_fdb = pin->GetBoolean("rad_vet","face_donor_both");
    // closure_redo_min (read only when named; default 1, 0 before): first-step closure
    // redos made whatever the change is
    if (named("closure_redo_min")) {
      cln_redo_m = pin->GetInteger("rad_vet","closure_redo_min");
    }
    // solver_mg_operator (read only when named; default true): the mg's residual on the
    // mesh with the whole operator, over tile and MeshBlock edges (VCycle)
    if (named("solver_mg_operator")) {
      cln_mgop = pin->GetBoolean("rad_vet","solver_mg_operator");
    }
    // closure_redo_relax (read only when named; default 1 = off): a first-step closure
    // redo (ClosureRedo) takes closure + w (end state's - closure) instead of the end
    // state's: under-relaxed, so a period-2 of the redo map (slope ~ -1 at a front whose
    // opacity jumps with T, e.g. the H front of a red supergiant) converges
    if (named("closure_redo_relax")) {
      cln_redo_w = pin->GetReal("rad_vet","closure_redo_relax");
      if (!(cln_redo_w > 0.0 && cln_redo_w <= 1.0)) {
        RadVetFatal("<rad_vet>/closure_redo_relax must be in (0, 1]");
      }
    }
    // closure_line_limit (read only when named; default true): the closure line's step past
    // the last set only at the share that the trend before it holds (ClosureTrend)
    if (named("closure_line_limit")) {
      cln_llim = pin->GetBoolean("rad_vet","closure_line_limit");
    }
    if (cln_fdb && !cln_fsf) {
      RadVetFatal("<rad_vet>/face_donor_both: only with face_surface = true");
    }
    // face_in (read only when named, false = off): the flux a thin cell sends back into a
    // thick neighbour at their face, not at its centre (RayFaceIn): beside a staircase of
    // thick cells the centre misses a third of it (3-D opaque spheres: E 10-13 % high)
    if (named("face_in")) cln_fin = pin->GetBoolean("rad_vet","face_in");
    // ray_book (read only when named, false = off): the rays' light booked in the cells
    // and through the faces it crosses, J from the standing light, h+- = the one-sided
    // face fluxes over J, above 1 a known flux (the rest), the books' source (BKS_S) in
    // the E row at the weight w its faces give the books' half ranges (rad_vet_rows.hpp
    // BookSource): E = J (rays/sc_book.cpp; spherical polar with ray_book_local,
    // rays/sc_book_loc.inc; docs/vet_clean/RAY_BOOK.md)
    if (named("ray_book")) cln_book = pin->GetBoolean("rad_vet","ray_book");
    // ray_book_face_f (read only when named, false; true with ray_book_local unless
    // named, BookLocalDefaults): with ray_book on sp, a thin cell's x1 F (its thin share's
    // target, HrCellFlux) is the area mean of its two x1 faces' energy fluxes (the E
    // row's), not c E times the centre rays' flux factor: the cell's mean F, not that at
    // its centre (the first shell over a bright inner face: the centre flux factor 2.8 %
    // above the cell's <H>/<J>, geo_exact_sp F_vac)
    if (named("ray_book_face_f")) cln_bkff = pin->GetBoolean("rad_vet","ray_book_face_f");
    cln_fin = cln_fin && !cln_book;   // (the books hold what face_in mends)
    cln_fin_ch = (cln_fin || cln_book) ? CLN_NFI + (cln_book ? CLN_NBK : 0) : 0;
    cln_bkh_ch = cln_book ? 1 : 0;
    // ray_slope (read only when named, false = off): an opaque, hotter cell beside a
    // thinner one keeps its slope of S up to their face, not its S (sc_segment.hpp), and
    // an x1 face takes the rays' light at the face, not at the centres (RayCarry)
    if (named("ray_slope")) cln_rslope = pin->GetBoolean("rad_vet","ray_slope");
    for (auto &b : pin->block) {
      if (b.block_name != "rad_vet") continue;
      for (auto &l : b.line) {
        // (ray_book's records have the same channels)
        if ((l.param_name == "face_in" || l.param_name == "ray_book") &&
            !l.rst.empty()) {
          cln_fin_rst = cln_fin_rst || ParameterInput::SameValue(l.rst, "true");
          if (l.param_name == "ray_book") {
            cln_bk_rst = cln_bk_rst || ParameterInput::SameValue(l.rst, "true");
          }
        }
        // (a file whose record holds the books' x1 bath sums, cln_bkh_ch)
        if (l.param_name == "ray_book_hin_rst" && !l.rst.empty()) {
          cln_bkh_rst = ParameterInput::SameValue(l.rst, "true");
        }
      }
    }
    // ray_book: this run's restart files hold the books' x1 bath sums (one channel); the
    // key in the file says so to the reader (a book file of an older code has no such
    // channel: it is read in the old layout, Time2RstAccept).  Not written without books
    // (their files unchanged)
    if (cln_book) {pin->SetBoolean("rad_vet", "ray_book_hin_rst", true);}
    // closure_ray_min: the centre of the rays' smooth share of the closure (StoreMoments:
    // C1 in log10(J/(ray_min E)) over [-1, 1]: no cell flips between the rays' closure
    // and the fill's from pass to pass); 0: the rays' closure wherever J > 0
    cln_raymin = pin->GetOrAddReal("rad_vet","closure_ray_min",1.0e-3);
    // cubed sphere: the gas phi momentum takes the faces' absorption as its r and theta;
    // the L_z it does not take is booked as the radiation's (LzBook)
    if (pmy_pack->pmesh->use_cubed_sphere) cln_lza = 2;
    cln_lzbook = (cln_lza == 2) || (pmy_pack->pmesh->use_spherical_polar &&
                                    pmy_pack->pmesh->three_d);
    if (cln_lzbook) {
      cln_lzpin = pin;
      for (int k1 = 0; k1 < 2; ++k1) {   // a restart file's non-finite value: NOTE, 0
        const std::string key = VetLzKey(k1 == 1);
        Real &v = (k1 == 1) ? cln_lzs1 : cln_lzl;
        v = pin->GetOrAddReal("rad_vet", key, 0.0);
        if (std::isfinite(v)) continue;
        if (global_variable::my_rank == 0) {
          std::cout << "### NOTE: <rad_vet>/" << key << " = " << v << " in the restart "
                    << "file is not finite: reset to 0 (the L_z ledger restarts from 0)"
                    << std::endl;
        }
        v = 0.0;
        pin->SetReal("rad_vet", key, 0.0);
      }
    }
    // a radial x1 (spherical polar, the cubed sphere): the radiation's x1-face torque, a
    // flux (LzBook, Lz_rflx); its total, K1 and last rate in the restart file
    cln_lzro = cln_lzbook && (pmy_pack->pmesh->use_spherical_polar ||
                              pmy_pack->pmesh->use_cubed_sphere);
    if (cln_lzro && pin->DoesParameterExist("rad_vet", "lz_ledger_rbt")) {
      std::istringstream is(pin->GetString("rad_vet", "lz_ledger_rbt"));
      is >> cln_lzr[0] >> cln_lzr[1] >> cln_lzrf >> cln_lzi[0] >> cln_lzi[1] >> cln_lzif;
    }
    // dbg_inf C (read when named): the first stage-1 write-back of cycle C gives rank
    // 0's first active cell a non-finite E iterate (tests the non-finite rejection)
    if (pin->DoesParameterExist("rad_vet","dbg_inf")) {
      cln_dbginf = pin->GetInteger("rad_vet","dbg_inf");
    }
    // dbg_lay_book (test, read when named): LAYBOOK, the energy flux through the coarse
    // faces of a layer interface, the coarse cell's own sum against its fine sub-faces'
    // area mean, before it takes that mean (LayerBook); LAYROW, what is left between the
    // two sides in the rows' flux (LayerRowBook).  ray_fvc: its own line (FVCLAY)
    // dbg_trk_node (test, read when named): so many ranks count as one node in ray_trk's
    // exchanges; the run must not change a bit
    if (pin->DoesParameterExist("rad_vet","dbg_trk_node")) {
      trk_node = pin->GetInteger("rad_vet","dbg_trk_node");
    }
    // dbg_trk_edge (test, read when named): ray_trk's segments begin so far on that the held
    // light's place 2^32 is among them (24 to 48 GB a rank); the run must not change a bit
    if (pin->DoesParameterExist("rad_vet","dbg_trk_edge")) {
      trk_edge = pin->GetBoolean("rad_vet","dbg_trk_edge");
    }
    if (pin->DoesParameterExist("rad_vet","dbg_lay_book")) {
      cln_laydbg = pmy_pack->pmesh->layered && pin->GetBoolean("rad_vet","dbg_lay_book");
      if (cln_laydbg) {fvc_dbg |= 1024;}
    }
    // dbg_reject C (read when named): once in cycle C a write-back closure above its
    // bound, at the check 2 - t2s of the solve t2s (tests the rejection)
    if (pin->DoesParameterExist("rad_vet","dbg_reject")) {
      cln_dbgrej = pin->GetInteger("rad_vet","dbg_reject");
    }
    // dbg_cone_state C (read when named): in cycle C (each stage, each attempt) the
    // stored state's first active cell of rank 0 gets F_3 = 2 c E before FluxConeState,
    // so its cut and the cut's L_z booking are exercised where the floors leave no cut
    if (pin->DoesParameterExist("rad_vet","dbg_cone_state")) {
      cln_dbgcone = pin->GetInteger("rad_vet","dbg_cone_state");
    }
    // dbg_poison = nan | big (TEST only, read when named; off in production): after each
    // fill, every slot outside an array's valid range gets a poison (NaN, or +1e300 where
    // fmax / fmin floors would swallow a NaN): the cell arrays' ghosts no exchange fills
    // and those past the depth a fill declares (GhostExchange, dep), the ragged rays'
    // out-of-slab slot and their band slots before each sweep (ScPoisonBand).  A legal
    // code never reads one: a poisoned run equals the unpoisoned one bitwise (geo_poison)
    if (pin->DoesParameterExist("rad_vet","dbg_poison")) {
      const std::string v = pin->GetString("rad_vet","dbg_poison");
      if (v == "nan") {cln_poison = std::numeric_limits<Real>::quiet_NaN();
      } else if (v == "big") {cln_poison = 1.0e300;
      } else if (v != "off") {
        std::cout << "### FATAL ERROR <rad_vet>/dbg_poison = " << v
                  << ": name nan, big or off" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      cln_poisonon = (v != "off");
    }
    // dbg_band_margin M (TEST only, read when named; 2): the rays' band holds M cells
    // past the reach (sc_setup.cpp, + vgd_xr); -1 on the slab (vgd_xr 1): the band only
    // the reach deep, the PLM foot's reads one row past its edge (ScPlmIn)
    if (pin->DoesParameterExist("rad_vet","dbg_band_margin")) {
      cln_bandmg = pin->GetInteger("rad_vet","dbg_band_margin");
      if (cln_bandmg < -1 || cln_bandmg > 2) {
        std::cout << "### FATAL ERROR <rad_vet>/dbg_band_margin = " << cln_bandmg
                  << ": -1, 0, 1 or 2" << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }
    // dbg_rst_sums C (read when named): DbgSums in cycles C .. C + 3
    if (pin->DoesParameterExist("rad_vet","dbg_rst_sums")) {
      cln_dbgsum = pin->GetInteger("rad_vet","dbg_rst_sums");
    }
    // preconditioner: mg (VCycle)
    {
    // layout_tile N: the mg acts on fixed N x N (x2, x3) tiles as on MeshBlocks, so the
    // solve is the same for every layout of whole tiles; layout_tile_x1 L: also on x1
    // segments of L cells (block-Jacobi at their ends)
    Mesh *pmt = pmy_pack->pmesh;
    if (pmt->layout_invariant && repro::block_mode && pmt->nmb_rootx1 > 1 &&
        !pin->DoesParameterExist("mesh", "layout_tile_x1")) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "several MeshBlocks along x1 need <mesh>/layout_tile_x1 "
                << "L (dividing meshblock nx1; the same in every layout), else the solve "
                << "depends on the x1 split (0: accept that)" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (repro::tile_n > 0 || repro::tile_n1 > 0) {
      const auto &mi = pmt->mb_indcs;
      const bool d3 = pmt->three_d;
      const int nt = (repro::tile_n > 0) ? repro::tile_n : mi.nx2;
      const int nt3 = (repro::tile_n > 0) ? repro::tile_n : mi.nx3;
      if (nt < 1 || mi.nx2 % nt != 0 || (d3 && mi.nx3 % nt3 != 0) ||
          (pmt->nmb_rootx1 != 1 && repro::tile_n1 == 0)) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "<mesh>/layout_tile N needs N dividing meshblock nx2 "
                  << "(and nx3) and one MeshBlock along x1 or <mesh>/layout_tile_x1"
                  << std::endl;
        std::exit(EXIT_FAILURE);
      }
      cln_mgt = {(repro::tile_n1 > 0) ? repro::tile_n1 : mi.nx1, nt, d3 ? nt3 : 1};
    }
    // solver_mg_levels N: the mg's coarse levels at most, each halving the tile's x2 and
    // x3 where even (>= 4); 0: the sweep alone
    cln_mgnl = pin->GetOrAddInteger("rad_vet","solver_mg_levels",cln_mgnl);
    if (cln_mgnl < 0) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<rad_vet>/solver_mg_levels N >= 0" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    }
    // sp / Cartesian: the faces' lateral stress from the cells' sums Y
    // (CsLateralStress), the cs form
    cln_ysum = pmy_pack->pmesh->multi_d && !pmy_pack->pmesh->use_cubed_sphere;
    // verbose (read when named): 0 the CLEAN cycle lines, warnings and events; 1 also
    // the per-solve diagnostics; 2 also the CLEAN PASS line of every pass
    if (pin->DoesParameterExist("rad_vet","verbose")) {
      cln_verbose = pin->GetInteger("rad_vet","verbose");
    }
    // the Newton passes' budget: each row relative to the cell's step budget (sum of its
    // gross terms), tolerance the step's time-error estimate within [newton_tol,
    // newton_conv_max], Eisenstat-Walker BiCGStab in that norm (max norm); the closure
    // pass to 0.1 newton_conv_max
    // newton_dv_tol (default 1e-7, H200 c487: passes -17 % t9, -29 % bsg; 0 = the old
    // test): the passes' velocity test |dv|/v_max at max(the budget's tolerance,
    // newton_dv_tol). The budget's
    // tolerance is the step's energy time-error estimate (t9 ~2e-10), and the velocity
    // change contracts ~10x per pass, so one or two passes per stage (most of them 0
    // Krylov) only finish the velocity test once E is settled
    {
      cln_dvtol = pin->GetOrAddReal("rad_vet","newton_dv_tol",1.0e-7);
      // closure_early: the step's one ray sweep takes stage 2's iterate as soon as its
      // remaining error, change x r/(1 - r) with stage 1's measured contraction r, is
      // below the pass tolerance (after pass 0), not always after pass 1
      cln_cearly = pin->GetOrAddBoolean("rad_vet","closure_early",false);
      // books_every: the printed energy and momentum books (verbose > 0) every n cycles
      cln_bookn = std::max(pin->GetOrAddInteger("rad_vet","books_every",1), 1);
      if (!(cln_dvtol >= 0.0)) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "<rad_vet>/newton_dv_tol must be >= 0" << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }
    // the cell flux of Phi (cln_phic) only where an output writes it
    for (auto it = pin->block.begin(); it != pin->block.end(); ++it) {
      if (it->block_name.compare(0, 6, "output") == 0 &&
          pin->DoesParameterExist(it->block_name, "variable") &&
          pin->GetString(it->block_name, "variable").compare("vet") == 0) {
        cln_phion = true;
      }
      // (vet_cell: only for the outputs that read it)
      if (it->block_name.compare(0, 6, "output") == 0 &&
          pin->DoesParameterExist(it->block_name, "variable") &&
          (pin->GetString(it->block_name, "variable").compare("vet_vsc") == 0 ||
           pin->GetString(it->block_name, "variable").compare("vet_thsw") == 0)) {
        vet_cello = true;
      }
    }
    // steady_init = given | steady: steady relaxes the radiation before step 1
    {
      const std::string ci = pin->GetOrAddString("rad_vet","steady_init","given");
      if (ci != "given" && ci != "steady") {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "<rad_vet>/steady_init = given | steady" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      cln_steady = (ci == "steady");
    }
    if (cln_steady) {
      // problem/star_ic_equil: its relax keys give the defaults
      const bool heq = pin->DoesParameterExist("problem","star_ic_equil") &&
                       pin->GetBoolean("problem","star_ic_equil");
      auto eqk = [&](const char *k, const Real d) {
        return (heq && pin->DoesParameterExist("problem", k)) ?
               pin->GetReal("problem", k) : d;
      };
      const int sn0 = static_cast<int>(eqk("star_ic_equil_relax_n", heq ? 40.0 : 50.0));
      // star_ic_equil on a fresh start: each round needs the converged steady relax (its
      // force and face luminosities are the steady state's); fewer passes than the
      // default hide a diverging equilibration (the timing decks' steady_n = 2 left the RSG
      // rounds drifting, L_top 6.5 -> 3.9e38, instead of failing)
      if (heq && !global_variable::restart_run &&
          pin->DoesParameterExist("rad_vet","steady_n") &&
          pin->GetInteger("rad_vet","steady_n") < sn0) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "<rad_vet>/steady_n = " << pin->GetInteger("rad_vet","steady_n")
          << " < " << sn0 << " with problem/star_ic_equil: the equilibration needs a "
          << "converged steady relax in every round (its force and luminosities are the "
          << "steady state's); a truncated relax hides a diverging equilibration.  Leave "
          << "steady_n at its default, or turn star_ic_equil off" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      cln_steady_n = pin->GetOrAddInteger("rad_vet","steady_n", sn0);
      cln_steady_dtfac = eqk("star_ic_equil_dtfac", 1.0e6);
      cln_steady_tol = pin->GetOrAddReal("rad_vet","steady_tol",1.0e-11);
    }
  }
}

}  // namespace radvet
