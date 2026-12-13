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
#include <string>
#include <tuple>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "hydro/hydro.hpp"
#include "mhd/mhd.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "utils/recipe.hpp"
#include "utils/repro_sum.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CheckKeys
//! \brief checks the <rad_vet> / <time> keys an input names: a replaced key names its
//! counterpart, unread keys are listed once, a key that would change the physics stops.

void RadiationVet::CheckKeys(ParameterInput *pin) {
  // block/key (* ends a prefix): nullptr read, "" no effect, "!" fatal unless off, "x"
  // removed (fatal when named), "=v" fatal unless v (old restart value), "+v" too, with a
  // NOTE where a restart file of an older code has no such key; else clean key
  static const char *tab[][2] = {
    {"rad_vet/implicit_bc_advect", ""}, {"rad_vet/implicit_bc_*", nullptr},
    // Time2GasTime: the slope-limited exchange and the positive flux state (removed)
    {"rad_vet/time2_gtime_slope", "+true"}, {"rad_vet/time2_gtime_pos", "+true"},
    // inner-flux time hooks: removed
    {"rad_vet/implicit_flux_x1min_mod_*", "x"},
    {"rad_vet/implicit_flux_x1min_ramp_*", "x"},
    {"rad_vet/implicit_flux_x1min_table*", "x"},
    {"rad_vet/implicit_flux_x1m*", nullptr},
    {"rad_vet/implicit_ebath_*", nullptr}, {"rad_vet/implicit_beam*", nullptr},
    {"rad_vet/implicit_cfl", nullptr},
    {"rad_vet/implicit_mr_*", nullptr}, {"rad_vet/implicit_det_trace", nullptr},
    {"rad_vet/implicit_tol", "newton_tol"}, {"rad_vet/implicit_lin_tol", "solver_tol"},
    // read by ImplicitInit; a value other than the clean key's prints a NOTE
    {"rad_vet/implicit_maxit", nullptr},
    {"rad_vet/implicit_tol_rel_max", nullptr},
    {"rad_vet/implicit_lin_maxit", nullptr},
    {"rad_vet/implicit_closure_lag", "closure_form"},
    {"rad_vet/time2_vet", "closure_form"}, {"rad_vet/time2_vet_col", "closure_form"},
    {"rad_vet/time2_vet_sc", "closure_form"},
    {"rad_vet/time2_vet_extrap", "closure_form"},
    {"rad_vet/advect_split", ""}, {"rad_vet/time2_one_pass_safety", ""},
    {"rad_vet/time2_lin_tol*", "solver_tol"},
    {"rad_vet/implicit_ghost_x1min", "!"}, {"rad_vet/ic_rad*", "steady_init"},
    {"rad_vet/implicit_predictor", "=step"}, {"rad_vet/implicit_predictor_tcap", "=1.1"},
    {"rad_vet/implicit_resid_fatal", nullptr},
    // the old scheme's predictor order: the layout of its restart files (Time2RstNchWant)
    {"rad_vet/implicit_predictor_order", nullptr},
    {"rad_vet/implicit_hold", nullptr}, {"rad_vet/implicit_pos_floor", nullptr},
    {"rad_vet/implicit_enthalpy", "=plm"}, {"rad_vet/implicit_pos_gas", "+true"},
    {"rad_vet/implicit_pos_gas_frac", "=1e-3"},
    {"rad_vet/implicit_pos_gas_cons", "+true"},
    {"rad_vet/implicit_pos_floor_cons", "=true"},
    {"rad_vet/implicit_pos_floor_gas_keep", "+1"},
    {"rad_vet/implicit_am_cs", "=true"}, {"rad_vet/be_legacy", "=false"},
    {"rad_vet/implicit_*", ""},
    // sdirk2 stage formation (Time2FormStage / Time2Stash) and dt_retry: read;
    // ImplicitSolve's acceptance, posfix and KE cap: none
    {"rad_vet/time2_k1_reset", "!"},   // K1 reset of held cells: removed
    {"rad_vet/time2_k1_redist", "=0"}, {"rad_vet/time2_k1_stiff", "=0"},
    {"rad_vet/time2_face_fct", "+true"},
    {"time/dt_retry_max", ""},
    // a rejected stage: always the backward-Euler redo of the cycle at its dt
    {"rad_vet/time2_reject", ""}, {"time/dt_retry_t2_be", "=0"},
    {"time/dt_retry_fac_t2", ""}, {"time/dt_retry_t2be_now", ""},
    {"rad_vet/time2_accept_fallback", ""}, {"rad_vet/time2_posfix*", ""},
    {"rad_vet/time2_inc_kecap", ""}, {"rad_vet/time2_pred_cap", ""},
    // implicit solve's position limiters, Zalesak round cap and x2 vet fields: none
    {"rad_vet/time2_adm_poslim", ""}, {"rad_vet/time2_dtr_poslim", ""},
    {"rad_vet/zalesak_cap_rounds", ""},
    {"rad_vet/time2_vet_x2_fields", ""},
    // cell-layout keys: removed
    {"rad_vet/clean_alpha", "x"}, {"rad_vet/clean_recon", "x"},
    {"rad_vet/clean_face_model", "x"}, {"rad_vet/clean_consistency_weight", "x"},
    {"rad_vet/clean_psi_eps", "x"}, {"rad_vet/clean_pos_*", "x"},
    {"rad_vet/clean_diag_cells", "x"}, {"rad_vet/clean_maxpos", "x"},
    {"rad_vet/clean_vfreeze", "x"}, {"rad_vet/clean_gas_exact", "x"},
    {"rad_vet/clean_yres", "x"}, {"rad_vet/clean_nl_efloor", "x"},
    {"rad_vet/clean_pc", "x"}, {"rad_vet/clean_pc_sweeps", "x"},
    {"rad_vet/clean_pc_factor*", "x"}, {"rad_vet/clean_pc_reuse", "x"},
    {"rad_vet/clean_dissip_power", "x"},
    {"rad_vet/clean_line_teams", "x"}, {"rad_vet/clean_line_solver", "x"},
    {"rad_vet/clean_line_chunk", "x"},
    {"rad_vet/clean_fv_*", "x"},   // FV rays: removed
    // explicit transport's face-flux and source options: only their old defaults
    {"rad_vet/thick_flux", "=none"}, {"rad_vet/ap_form", "=alpha2"},
    {"rad_vet/reconstruct", "=plm"}, {"rad_vet/split_vel", "=recon"},
    {"rad_vet/source_form", "=full"}, {"rad_vet/f_source", "=cell"},
    {"rad_vet/dbg_tensor", "=none"}, {"rad_vet/dbg_tensor_tilt", ""},
    // the one value left
    {"rad_vet/scheme", "=clean"}, {"rad_vet/clean_layout", "=staggered"},
    {"rad_vet/clean_rays", "=sc"}, {"rad_vet/clean_halo_direct", "=true"},
    {"rad_vet/clean_cs_lz_abs", "=2"}, {"rad_vet/clean_stag_csvec_radial", "=true"},
    {"rad_vet/clean_stag_flim", "=false"}, {"rad_vet/clean_pass_damp", "=0"},
    {"rad_vet/clean_conv_est_f", "=false"}, {"rad_vet/clean_retry_budget", "=true"},
    {"rad_vet/vet_gd_twin", "=false"},
    // study keys: removed
    {"rad_vet/clean_stag_colflux", "=false"}, {"rad_vet/clean_stag_fwb_cart", "=false"},
    {"rad_vet/flux_cone_gas", "=false"}, {"rad_vet/flux_cone_line", "=false"},
    {"rad_vet/fwb_line", "=false"},
    {"rad_vet/clean_stag_fwb_stage", "=false"}, {"rad_vet/clean_stag_fwb_t2", "=false"},
    {"rad_vet/clean_stag_rayratio", "=false"}, {"rad_vet/clean_vel_settled", "=false"},
    {"rad_vet/clean_xt_cons", "=false"}, {"rad_vet/clean_xt_norm", "=false"},
    {"rad_vet/dbg_energy_tally", "=false"},
    {"rad_vet/doppler_face", "=donor"}, {"rad_vet/vet_gd_rotate_stretch", "=0.02"},
    {"rad_vet/vet_rotate_avg_ema_dema", "=false"},
    {"rad_vet/vet_rotate_avg_ema_diag", "=0"}, {"rad_vet/vet_rotate_avg_ema_lc", "=0"},
    {"rad_vet/vet_rotate_avg_ema_tau", "=0"},
    // linear solve and passes: constants
    {"rad_vet/clean_bicg_stall_its", "=0"}, {"rad_vet/clean_bicg_stall_fac", "=0.99"},
    {"rad_vet/clean_init_cnorm", "=1e-10"}, {"rad_vet/clean_lin_cnorm", "=1e-10"},
    {"rad_vet/clean_lin_pass", "+true"}, {"rad_vet/clean_maxpic", "=12"},
    {"rad_vet/clean_nl_norm", "=global"}, {"rad_vet/clean_troot_rtol", "=1e-13"},
    {"rad_vet/clean_gas_newton_switch", "+4"},
    {"rad_vet/clean_gas_newton_switch_min", "+6"}, {"rad_vet/clean_stall_fac", "=0.5"},
    {"rad_vet/clean_gas_secant", "+max_stage2"}, {"rad_vet/clean_pred_stage", "=false"},
    {"rad_vet/clean_pred_xch", "+true"}, {"rad_vet/clean_predict", "=true"},
    // closure: constants
    {"rad_vet/clean_fill_passes", "=8"}, {"rad_vet/clean_fill_cs_remap", "=false"},
    {"rad_vet/clean_ring_jmin", "=true"},
    {"rad_vet/clean_ray_cut_margin", "=10"}, {"rad_vet/clean_ray_cut_taumin", "=0"},
    {"rad_vet/polar_ring_avg", "=false"}, {"rad_vet/clean_w_face_min", "=false"},
    // face coefficients and bracket: constants
    {"rad_vet/clean_bc", "=halfrange"}, {"rad_vet/clean_bc_area", "=true"},
    {"rad_vet/clean_face_area", "=false"}, {"rad_vet/clean_face_hctau", "+true"},
    {"rad_vet/clean_face_jse", "=true"}, {"rad_vet/clean_face_jse_cell", "=false"},
    {"rad_vet/clean_face_opac", "+harmonic"}, {"rad_vet/clean_w_fse", "=true"},
    {"rad_vet/clean_w_fse_tau", "=true"}, {"rad_vet/clean_source_convex", "=true"},
    {"rad_vet/clean_cs_lz_bnd_free", "+true"}, {"rad_vet/clean_stag_eicarry", "+true"},
    {"rad_vet/clean_wb_floor_fail", "=false"}, {"rad_vet/clean_rst_mshare", "=true"},
    {"rad_vet/clean_rot_ring_fill_rst", "=true"},
    {"rad_vet/clean_gas_tfloor", "=true"}, {"rad_vet/clean_wb_fct", "+true"},
    {"rad_vet/clean_xt_exact", "+cons"}, {"rad_vet/clean_stag_central", "+true"},
    {"rad_vet/clean_stag_upwind_central", ""},
    {"rad_vet/clean_stag_fs_line", "+pcr"},
    {"rad_vet/clean_stag_pcr", "=true"}, {"rad_vet/clean_stag_opac_update", "+true"},
    {"rad_vet/clean_stag_opac_drag", "+true"}, {"rad_vet/clean_stag_lat_sums", "+true"},
    {"rad_vet/clean_stag_mg_color", "+mirror"}, {"rad_vet/clean_stag_tie_gid", "+true"},
    {"rad_vet/clean_stag_xdonor", "+lag"}, {"rad_vet/clean_stag_xsrc", "+true"},
    {"rad_vet/clean_stag_vimp", "=true"}, {"rad_vet/clean_stag_vimp_cs", "+true"},
    // write-back, time scheme and restart writer: constants
    {"rad_vet/time2_cfl_post", "=true"}, {"rad_vet/time2_enth_be", ""},
    {"rad_vet/time2_fref_wacc", "=true"}, {"rad_vet/time2_gtime_mom", "=true"},
    {"rad_vet/zalesak_active", "+true"}, {"rad_vet/zalesak_halo_skip", "=true"},
    {"rad_vet/restart_pack_per_mb", "=true"}, {"rad_vet/cs_seam_avg", ""},
    // rays and rotation: constants; rules (recipe::Rule): the rotation axis (3d on the
    // cubed sphere), the cross-fade and the advancing window (the ring), ema_wb (curved
    // meshes), the global band (full sphere), the slope at a set change (a Cartesian set)
    {"rad_vet/vet_gd_rotate_axis", nullptr}, {"rad_vet/vet_gd_rotate_xfade", nullptr},
    {"rad_vet/vet_rotate_advance", nullptr}, {"rad_vet/vet_rotate_avg_ema_wb", nullptr},
    {"rad_vet/vet_gd_band_global", nullptr}, {"rad_vet/vet_gd_rotate_slope", nullptr},
    {"rad_vet/vet_gd_rotate_slope_frac", nullptr},
    {"rad_vet/vet_gd_rotate_align", "=true"}, {"rad_vet/vet_gd_rotate_t0", "=0"},
    {"rad_vet/vet_gd_rotate_xfade_m", "=0"}, {"rad_vet/vet_rotate_avg_weight", "=j"},
    {"rad_vet/vet_rotate_avg_ema_change", "=0.05"},
    {"rad_vet/vet_rotate_avg_ema_change_j", "=true"},
    {"rad_vet/vet_gd_halo_compact", "+2"}, {"rad_vet/vet_interp", "+auto"},
    {"rad_vet/vet_seg", "+jump"}, {"rad_vet/vet_seg_plateau", "=false"},
    {"rad_vet/vet_scatter_form", "=ma"}, {"rad_vet/vet_scatter_j", "=relaxed"},
    {"rad_vet/vet_source_noesrc_h2be", "=true"}, {"rad_vet/vet_tensor", "+full"},
    {"rad_vet/vet_sc_kernel", "!"},
    {"rad_vet/vet_col_lat_cut_thin", "+1"},
    // early files' names of clean_stag_fs_line
    {"rad_vet/clean_stag_fs_pcr", "=true"}, {"rad_vet/clean_stag_fs_pcr_cs", "=true"},
    // old solver's diagnostics, multi-rate, coupling split, K1 FCT: removed
    {"rad_vet/dbg_energy_audit", "!"}, {"rad_vet/dbg_cs_metric_selftest", "!"},
    {"rad_vet/implicit_det_trace", "!"}, {"rad_vet/dbg_hydro_off", "!"},
    {"rad_vet/time2_k1_fct", "!"}, {"rad_vet/implicit_mr_every", "!"},
    {"rad_vet/coupling_split", "!"},
    // Zalesak fixed-point and local-round variants: only off
    {"rad_vet/zalesak_converge", "!"}, {"rad_vet/zalesak_local_rounds", "!"},
    {"rad_vet/zalesak_colsweep", "!"},
    // old step history: never kept, its restart channels are skipped
    {"rad_vet/clean_skip_time2_hist", "=true"},
    // sdirk2 start probe: only be
    {"rad_vet/time2_start", "=be"},
    // extrapolated vet_sc builds: only 1
    {"rad_vet/vet_sc_every", "=1"},
    // restart fingerprints (debug hook): removed
    {"rad_vet/dbg_rst_fp*", "x"},
    // explicit transport's sub-cycling: removed
    {"rad_vet/cfl_rad", ""}, {"rad_vet/subcycle", ""},
    // vet_gd twin and symmetric reference: inert here (with vet_gd, a twin named true
    // stops in rad_vet.cpp)
    {"rad_vet/vet_gd_twin*", ""},
    {"rad_vet/vet_gd_symref*", ""},
    {"rad_vet/vet_gd_async", "!"}, {"rad_vet/time2_stage_theta", "!"},
    {"rad_vet/time2_stage_local_be", "!"},
    // study keys: removed
    {"rad_vet/vet_gd_smooth", "!"}, {"rad_vet/vet_dump", "=none"},
    {"rad_vet/vet_dump_every", ""}, {"rad_vet/vet_gd_halo_cache_mb", "!"},
    {"rad_vet/vet_gd_beam", "!"}, {"rad_vet/vet_gd_beam_*", "x"},
    {"rad_vet/vet_gd_beam2_*", "x"}, {"rad_vet/vet_gd_mms", "!"},
    {"rad_vet/vet_gd_hr_split", "=none"}, {"rad_vet/vet_gd_hr_split_*", ""},
    {"rad_vet/vet_gd_hr_latfit", "=-1"}, {"rad_vet/vet_gd_hr_latfit_*", ""},
    {"rad_vet/sp_face_sync", "!"}, {"rad_vet/sp_face_sync_relax", ""},
    // column formal solution, its lateral correction, relaxed lagged source: no effect
    {"rad_vet/vet_col_ncore", ""}, {"rad_vet/vet_col_nsub", ""},
    {"rad_vet/vet_col_nmu", ""}, {"rad_vet/vet_col_fk_min", ""},
    {"rad_vet/vet_col_reflect_top", ""}, {"rad_vet/vet_col_axis", "=radial"},
    {"rad_vet/vet_col_surface_*", ""},
    {"rad_vet/vet_col_lat", ""}, {"rad_vet/vet_col_lat_offdiag", ""},
    {"rad_vet/vet_col_lat_posfix", ""}, {"rad_vet/vet_every", "=1"},
    {"rad_vet/vet_col_every", "=1"}, {"rad_vet/vet_source", ""},
    {"rad_vet/vet_col_source", ""}, {"rad_vet/vet_gd_replace", ""},
    {"rad_vet/vet_gd_tangential", ""}, {"rad_vet/vet_gd_rotate_slope_reuse", ""},
    {"rad_vet/time2_vet_source*", ""}, {"rad_vet/time2_vet_col_source*", ""},
    {"rad_vet/cs_vertex_mono*", ""},
    // old solver's diagnostics and vet_col build keys: no effect
    {"rad_vet/report_newton_fb", ""}, {"rad_vet/dbg_t2_admiss", ""},
    {"rad_vet/dbg_opac_part", ""}, {"rad_vet/doppler_vel_dbg", ""},
    {"rad_vet/dbg_trans_memory", ""}, {"rad_vet/dbg_cell_lo", ""},
    {"rad_vet/dbg_cell_hi", ""}, {"rad_vet/vet_col_lat_posfix_force", ""},
    {"rad_vet/vet_col_lat_dump", ""}, {"rad_vet/vet_col_lat_dump_every", ""},
    {"rad_vet/polar_ring_avg_lump", "!"}, {"rad_vet/polar_ring_avg_gz", "!"},
    {"rad_vet/time2_vstage", ""}, {"rad_vet/vet_col_order2", ""},
    {"rad_vet/vet_col_team", ""}, {"rad_vet/vet_col_team_size", ""},
    {"rad_vet/vet_col_chunk", ""}, {"rad_vet/vet_col_spread", ""},
    // vet_sc on several MeshBlocks: ray kernel, angle sweep and lag removed
    {"rad_vet/vet_mb_kernel", "x"}, {"rad_vet/vet_mb_tblock*", "x"},
    {"rad_vet/vet_mb_mom_fuse", "x"}, {"rad_vet/vet_mb_mom_batch", "x"},
    {"rad_vet/vet_mb_halo", "x"}, {"rad_vet/vet_mb_overlap", "x"},
    {"rad_vet/vet_mb_angles", "x"}, {"rad_vet/vet_mb_lag", "x"},
    {"rad_vet/vet_mb_agroup", "=1"}, {"rad_vet/vet_mb_agg", "=true"},
    // vet_sc Milne diagnostic: removed
    {"rad_vet/vet_milne", "!"},
    // vet_path = cells: removed (decks and restart files store none)
    {"rad_vet/vet_path", "=none"},
    // vet_seg_cross: removed
    {"rad_vet/vet_seg_cross", "!"},
    // vet_col_lat depth cut: the clean rays always start at the first shell
    {"rad_vet/vet_col_lat_taucut", ""},
    // vet_gd upwind profile shift and dense shell launch: removed
    {"rad_vet/vet_gd_upwind", "=bilinear"}, {"rad_vet/vet_gd_upwind_*", ""},
    {"rad_vet/vet_gd_shell_list", "=true"},
    // cs sweep's pipelined direction groups: removed
    {"rad_vet/vet_gd_cs_xgroups", "=1"},
    // inward-only band ring slabs: removed
    {"rad_vet/vet_gd_band_ring_inward", "!"},
    // staggered increment and cross-flux study forms: removed
    {"rad_vet/clean_stag_kpos", "!"}, {"rad_vet/clean_stag_kpat", "=false"},
    {"rad_vet/clean_stag_kreal", "!"}, {"rad_vet/clean_stag_xsweep", "!"},
    {"rad_vet/clean_stag_xpat", "!"}, {"rad_vet/clean_thin_donor", "!"},
    {"rad_vet/clean_stag_stencil", "=true"}, {"rad_vet/clean_stag_sbimp", "!"},
    {"rad_vet/clean_lz_bnd_free", "!"}, {"rad_vet/clean_stag_thinf_held", "!"},
    {"rad_vet/clean_face_hclat", "!"},
    {"rad_vet/clean_ray_source_relaxed", "!"},
    // removed, named by decks or restart files: seam clamp, pass print, fixed set's band
    // reach (covered by the bound's band); halo depth cap and ray cut only at kept values
    {"rad_vet/cs_cross_mono", ""}, {"rad_vet/clean_nl_print", ""},
    {"rad_vet/vet_gd_reach", ""}, {"rad_vet/clean_halo_depth", "=0"},
    {"rad_vet/clean_ray_cut", "=true"},
    // one value in use: no reduced speed of light (so no RSLA check), the explicit
    // face-flux prefactor, the SC flux axis, the backward-Euler path by time_scheme,
    // the floor-cap counters by the mesh cell volume
    {"rad_vet/chat_over_c", "=1"}, {"rad_vet/rsla_force", "=false"},
    {"rad_vet/rsla_vmax", "=-1"}, {"rad_vet/rsla_warn", "=0.1"},
    {"rad_vet/scaled_prefactor", "=20"}, {"rad_vet/vet_axis", "=flux"},
    {"rad_vet/time2_be_only", "=false"}, {"rad_vet/floorcap_mesh_vol", "=true"},
    // half-range face fluxes of time-dependent gd rays (SDIRK2, static start): fixed;
    // the other closures and csc: removed
    {"rad_vet/hrflux", "=true"}, {"rad_vet/hrflux_rays", "=gd"},
    {"rad_vet/hrflux_gd_extrap", "=true"}, {"rad_vet/hrflux_gd_consistency", "=true"},
    {"rad_vet/hrflux_rays_td", "=true"}, {"rad_vet/hrflux_rays_td_sdirk2", "=true"},
    {"rad_vet/hrflux_rays_td_bdf2", "=false"}, {"rad_vet/hrflux_rays_td_bdf2_ratio", "x"},
    {"rad_vet/hrflux_rays_td_init", nullptr}, {"rad_vet/hrflux_face_f", "=true"},
    {"rad_vet/hrflux_telegraph", "=true"}, {"rad_vet/hrflux_trunk_telegraph", "=true"},
    {"rad_vet/hrflux_pi_tau", "=true"}, {"rad_vet/hrflux_budget", "=true"},
    {"rad_vet/hrflux_pass_contract", "=true"}, {"rad_vet/hrflux_expo", "=false"},
    {"rad_vet/hrflux_pass0_budget", "=false"}, {"rad_vet/hrflux_sweeps", "=1"},
    {"rad_vet/hrflux_kappa_max", "x"}, {"rad_vet/hrflux_pc_columns", "x"},
    {"rad_vet/hrflux_ray_drag", "x"}, {"rad_vet/hrflux_table_mb", "x"},
    // the Newton passes: the budget norm (max norm, closure pass held to 0.1
    // newton_conv_max); the gd wall ghosts from the 3 nearest directions
    {"rad_vet/newton_conv", "=budget"}, {"rad_vet/newton_closure_budget", "=true"},
    {"rad_vet/newton_maxnorm", "=true"}, {"rad_vet/vet_gd_wall_interp", "=true"},
    {"rad_vet/vet_gd_wall_sym", "=true"}, {"rad_vet/vet_gd_theta_seam_sym", "=true"},
    {"rad_vet/csc", "=false"},
    {"rad_vet/csc_zones", "=false"}, {"rad_vet/csc_*", "x"},
    // face F solve and its bounds: removed (the face fluxes are the half ranges')
    {"rad_vet/closure_consistency", "=false"}, {"rad_vet/flux_cone_emax", "=false"},
    {"rad_vet/lz_telescope", "=false"},
    // |F| <= c E (HrCellFlux, FluxConeState), its L_z the gas's: always
    {"rad_vet/flux_cone", "=true"}, {"rad_vet/flux_cone_lz", ""},
    {"rad_vet/lz_spin", ""},
    {"rad_vet/clean_stag_fwb", "=false"}, {"rad_vet/clean_stag_fwb_ring", "=false"},
    {"rad_vet/clean_stag_freal", "=false"}, {"rad_vet/clean_stag_fschur", "x"},
    {"rad_vet/clean_stag_fsweeps", "x"},
    // study and debug keys, removed
    {"rad_vet/time2_dbg_fail", "x"}, {"rad_vet/opac_abs_*", "x"},
    {"rad_vet/closure_sphere_radius", "x"}, {"rad_vet/update_mcap", "=false"},
    // C's face forms: the thick donor's half range into a thin cell, the face_thin tilt
    {"rad_vet/face_ray_tau", "=half"}, {"rad_vet/face_thin", "=true"},
    // C's iteration and solver forms: the ray cut on, the mg's red-black sweep, the
    // write-back's local exchange, the E floor's gas energy, held Dirichlet cells, 16
    // BE steps after a stage fallback, the full ray source in BE solves, wb_level's
    // automatic bins; the old implicit_* caps (newton_maxit, solver_maxit,
    // newton_conv_max are read)
    {"rad_vet/ray_cut", "=true"}, {"rad_vet/solver_sweep", "=rb"},
    {"rad_vet/update_exchange_local", "=true"}, {"rad_vet/implicit_pos_floor", "=true"},
    {"rad_vet/implicit_hold", "=true"}, {"rad_vet/time2_auto_be", "=16"},
    {"rad_vet/vet_source_noesrc", "=false"}, {"rad_vet/wb_level_bins", "=auto"},
    {"rad_vet/implicit_maxit", ""}, {"rad_vet/implicit_lin_maxit", ""},
    {"rad_vet/implicit_tol_rel_max", ""},
    // C's ray boundary forms (VetBcInit) and the curved meshes' gd rays
    {"rad_vet/vet_bc_inner", "=auto"}, {"rad_vet/vet_gd_inner", "=auto"},
    {"rad_vet/vet_bc_reflect", "=auto"}, {"rad_vet/vet_bc_bath", "=true"},
    {"rad_vet/vet_bc_diff", "=face"}, {"rad_vet/vet_gd", "=true"},
    // opacities of the Newton passes 0, 1, 2, then frozen; the split work's stiff form
    {"rad_vet/gas_opac_passes", "=3"}, {"rad_vet/force_reference_work_stiff", "=true"},
    // a rotating set's one form (RotAvgParse): the time clock, no window average; a
    // clamped (inexact) lateral read of the gd sweep is fatal
    {"rad_vet/vet_gd_rotate_every", "=0"}, {"rad_vet/vet_rotate_avg", "=0"},
    {"rad_vet/vet_gd_allow_clamp", "=false"}};
  const bool say = (global_variable::my_rank == 0);
  std::string none;
  std::vector<std::string> drop;
  for (InputBlock &ib : pin->block) {
    if (ib.block_name != "rad_vet" && ib.block_name != "time") continue;
    for (InputLine &ln : ib.line) {
      const std::string k = ib.block_name + "/" + ln.param_name, &v = ln.param_value;
      for (const auto &t : tab) {
        const std::string p(t[0]);
        const size_t n = p.size() - (p.back() == '*');
        if (k.compare(0, n, p, 0, n) != 0 || (n == p.size() && k.size() != n)) continue;
        if (t[1] == nullptr) break;
        // handled here: never reported as unread (a default-echo line: no message)
        ln.accessed = true;
        std::string c(t[1]);
        if (c[0] == '+') c[0] = '=';
        // (a removed key's value counts also where an older code recorded its default)
        if (ln.param_comment == ParameterInput::default_comment &&
            !(c[0] == '=' && global_variable::restart_run)) break;
        // a value only the restart file holds (no deck or command line names it): NOTE,
        // the code runs its fixed value; a named one: FATAL
        auto stop = [&](const std::string &msg, const std::string &runs) {
          if (ln.origin != ParameterInput::kOriginRestart) RadVetFatal(msg);
          if (say) std::cout << "### NOTE: <" << k << "> = " << v << " is stored in the "
                             << "restart file (not named): the key was removed, the code "
                             << "runs " << runs << std::endl;
        };
        if (c == "x") {
          stop("<" + k + "> belonged to a removed path (the cell layout, the FV rays, a "
               "debug hook removed or a retired study key); remove it from the input",
               "without it");
        } else if (c[0] == '=' && !ParameterInput::SameValue(v, c.substr(1))) {
          stop("<" + k + "> = " + v + ": the key was removed, the code runs " +
               c.substr(1) + " (name " + ln.param_name + "=" + c.substr(1) +
               " to continue so)", c.substr(1));
        } else if (c == "!" && v != "false" && v != "0" && v != "off") {
          stop("<" + k + "> = " + v + " has no counterpart in scheme = clean", "it off");
        }
        if (c.empty() || c == "!") none += " " + k;   // (accepted value)
        if (c != "!" && c[0] != '=' && k.compare(0, 17, "rad_vet/implicit_") == 0) {
          drop.push_back(ln.param_name);
        }
        if (say && !c.empty() && c != "!" && c[0] != '=') {
          std::cout << "### WARNING (scheme = clean): <" << k << "> has no effect, the "
                    << "clean solve reads <rad_vet>/" << c << std::endl;
        }
        break;
      }
    }
  }
  if (say && !none.empty()) {
    std::cout << "### WARNING (scheme = clean): no effect:" << none << std::endl;
  }
  if (say && global_variable::restart_run &&
      !pin->DoesParameterExist("rad_vet", "rst_version")) {
    std::string mv;
    for (const auto &t : tab) {
      const std::string k = t[0], b = k.substr(0, k.find('/'));
      if (t[1] == nullptr || t[1][0] != '+' ||
          pin->DoesParameterExist(b, k.substr(b.size() + 1))) continue;
      mv += " " + k.substr(b.size() + 1) + "=" + (t[1] + 1);
    }
    if (!mv.empty()) {
      std::cout << "### NOTE: the restart file is of an older code and holds no value of "
                << "these removed keys; where they apply the code runs" << mv
                << std::endl;
    }
  }
  // implicit_* keys the clean solve does not read leave a fresh run's input, so
  // ImplicitInit parses its defaults; a restart keeps its file's keys (its layout)
  for (InputBlock &ib : pin->block) {
    if (ib.block_name != "rad_vet" || global_variable::restart_run) continue;
    ib.line.remove_if([&](const InputLine &ln) {
      return std::find(drop.begin(), drop.end(), ln.param_name) != drop.end();
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ReadSchemeKeys
//! \brief keys of the implicit scheme

void RadiationVet::ReadSchemeKeys(ParameterInput *pin) {
  // keys of the clean solve (rad_vet_tasks.cpp)
  const bool nw = !global_variable::restart_run;
  // the fresh default of a scheme key, on a restart without it too (fix)
  auto fix = [&](const char *k, const char *v, const char *o) {
    return nw || recipe::Fix(pin, "rad_vet", k, v, o);
  };
  {
    CheckKeys(pin);
    // rst_version: a restart file without it is of an older code; a key it does not hold
    // whose old value differs from the code's must be named
    if (!nw && !pin->DoesParameterExist("rad_vet","rst_version")) {
      auto has = [&](const char *k) {return pin->DoesParameterExist("rad_vet", k);};
      const bool curved = pmy_pack->pmesh->use_spherical_polar ||
                          pmy_pack->pmesh->use_cubed_sphere;
      const bool crv = curved && VetCurvedRays(pin);
      const bool rot = has("vet_gd_rotate_dt") &&
                       (pin->GetString("rad_vet","vet_gd_rotate_dt") == "auto" ||
                        pin->GetReal("rad_vet","vet_gd_rotate_dt") > 0.0);
      const bool be = !has("time_scheme") ||
                      pin->GetString("rad_vet","time_scheme") == "be";
      const std::vector<std::tuple<const char*, const char*, bool>> old = {
          {"scheme", "clean", true}, {"clean_layout", "staggered", true},
          {"clean_rays", "sc", crv}, {"be_legacy", "false", be},
          {"implicit_enthalpy", "plm", true},
          {"vet_gd_rotate_stretch", "0.02", rot},
          {"vet_gd_rotate_slope", "correct", !curved && rot},
          {"vet_rotate_advance", "true", crv && has("vet_rotate_avg") &&
           pin->GetInteger("rad_vet","vet_rotate_avg") > 1},
          {"vet_rotate_avg_ema_wb", "true", crv && has("vet_rotate_avg_ema") &&
           pin->GetReal("rad_vet","vet_rotate_avg_ema") >= 1.0}};
      for (const auto &[k, v, need] : old) {
        if (!need || has(k)) continue;
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "<rad_vet>: the restart file does not hold " << k
          << " and is of "
          << "an older code, which ran another value; the code runs " << v << " (name "
          << k << "=" << v << " to continue so; inputs/stars/restart_old_files.txt)"
          << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }
    pin->GetOrAddInteger("rad_vet","rst_version",1);
    // closure_w_c0/c1: thin share w = smoothstep((g - c0)/(c1 - c0)), g = max(|H|/J,
    // eps C1/1.5), eps = 1 - (1 - min(kappa_P/chi, 1))(1 - exp(-chi V/A_f)): upwind
    // streaming where the field is anisotropic, not merely non-local
    cln_c0 = pin->GetOrAddReal("rad_vet","closure_w_c0",0.3);
    cln_c1 = pin->GetOrAddReal("rad_vet","closure_w_c1",0.6);
    // closure_c1_line = true (default, USER 12-13): C1 of the stages on the line of the
    // sets (second order in time); false: from the newest set (O(dt) in order_time)
    cln_c1line = pin->GetOrAddBoolean("rad_vet","closure_c1_line",true);
    // advect_face (read only when named): the normal velocity that carries E through a
    // face: mean (default) of the two cells; hydro: the mass flux's (FaceSlip)
    if (pin->DoesParameterExist("rad_vet","advect_face")) {
      const std::string af = pin->GetString("rad_vet","advect_face");
      if (af != "mean" && af != "hydro") {
        RadVetFatal("<rad_vet>/advect_face = mean | hydro");
      }
      if (af == "hydro") {
        Mesh *pm = pmy_pack->pmesh;
        hydro::Hydro *ph = pmy_pack->phydro;
        const std::string it = pin->GetString("time","integrator");
        mhd::MHD *pb = pmy_pack->pmhd;
        const bool ok = (pb != nullptr) ?
            (pb->rsolver_method == MHD_RSolver::advect ||
             pb->rsolver_method == MHD_RSolver::llf ||
             pb->rsolver_method == MHD_RSolver::hlle ||
             pb->rsolver_method == MHD_RSolver::hlld ||
             pb->rsolver_method == MHD_RSolver::lhlld) :
            (ph != nullptr && (ph->rsolver_method == Hydro_RSolver::advect ||
             ph->rsolver_method == Hydro_RSolver::hllc ||
             ph->rsolver_method == Hydro_RSolver::lhllc));
        if (!ok || pm->multilevel || (it != "rk1" && it != "rk2" && it != "rk3")) {
          RadVetFatal("<rad_vet>/advect_face = hydro needs rk1, rk2 or rk3, no SMR, and "
                      "<hydro> with rsolver = hllc, lhllc or advect or <mhd> with a "
                      "non-relativistic one");
        }
        auto &id = pm->mb_indcs;
        const int nmb = pmy_pack->nmb_thispack, n1 = id.nx1 + 2*id.ng;
        const int n2 = pm->multi_d ? id.nx2 + 2*id.ng : 1;
        const int n3 = pm->three_d ? id.nx3 + 2*id.ng : 1;
        Kokkos::realloc(cln_slip, nmb, 3, n3, n2, n1);
        Kokkos::realloc((pb != nullptr) ? pb->rhof : ph->rhof, nmb, 3, n3, n2, n1);
      }
    }
    // lz_return: where the L_z goes that the thin share takes off the cells' F_phi rows:
    // none (default): nowhere, the L_z ledger holds it (no return, USER 12-12); ring back
    // into F_phi of its ring; star to all gas as one rigid rotation (lz_spin)
    {
      const std::string lr = pin->GetOrAddString("rad_vet","lz_return","none");
      if (lr != "ring" && lr != "star" && lr != "none") {
        RadVetFatal("<rad_vet>/lz_return = ring | star | none");
      }
      cln_lzstar = (lr == "star");
      cln_lznone = (lr == "none");
    }
    // ray_foot: the rays' upwind intensity, overlap (the conservative SC foot) by default;
    // corners by name (a restart of a run without the key: CLEAN WARNING, it ran corners)
    {
      const std::string rf = pin->GetOrAddString("rad_vet","ray_foot","overlap");
      vgd_foot = (rf == "overlap");
      if (!vgd_foot && rf != "corners") {
        RadVetFatal("<rad_vet>/ray_foot = corners | overlap");
      }
      // ray_foot_layers: the shells of a layered mesh. finest (the default): every
      // layer's shell on the finest lateral lattice, a coarse cell f x f of its flat
      // facets, so that shells nest at any radial step; own: each layer's own facets (a
      // 2:1 interface then needs (half a coarse cell)^2 below the radial step)
      const bool fx = recipe::Fix(pin, "rad_vet", "ray_foot_layers", "finest", "own");
      const std::string rl = pin->GetOrAddString("rad_vet", "ray_foot_layers",
                                                 fx ? "finest" : "own");
      vgd_ovfine = (rl == "finest");
      if (!vgd_ovfine && rl != "own") {
        RadVetFatal("<rad_vet>/ray_foot_layers = finest | own");
      }
    }
    cln_tol = pin->GetOrAddReal("rad_vet","solver_tol",1.0e-10);
    // newton_maxit, solver_maxit, newton_conv_max; a linear solve at solver_maxit leaves
    // its iterate to the next pass
    cln_maxnl = pin->GetOrAddInteger("rad_vet","newton_maxit",200);
    t2_spl = pin->GetOrAddBoolean("rad_vet","t2_stage_pos",false);   // (Time2StagePos)
    recipe::Old(pin, "rad_vet", "solver_maxit", "800");
    pin->FreshDefault("rad_vet", "solver_maxit", "200");
    cln_maxit = pin->GetOrAddInteger("rad_vet","solver_maxit",nw ? 200 : 800);
    // newton_conv_max 1e-7: the cap is for symmetry, not time accuracy (iterates settled
    // only to the time error leave a mirror asymmetry that a lateral mode grows)
    cln_bmax = pin->GetOrAddReal("rad_vet","newton_conv_max",1.0e-7);
    cln_tol_nl = pin->GetOrAddReal("rad_vet","newton_tol",1.0e-11);
    // face_average: chi of an inner face (FaceChi) and D E at a lateral face of sp, cs
    // (HrPi); split: the harmonic (x1) and the plain mean, depth: both by optical depth.  The
    // old names face_opacity_x1 and face_pressure_lat set one each, read only when named
    auto named = [&](const char *key) {return pin->DoesParameterExist("rad_vet",key);};
    const bool fan = named("face_average");
    std::string fa = "split";
    if (fan || !(named("face_opacity_x1") || named("face_pressure_lat"))) {
      fa = pin->GetOrAddString("rad_vet","face_average","depth");
    }
    if (fa != "split" && fa != "depth") {
      RadVetFatal("<rad_vet>/face_average = split | depth");
    }
    auto by_depth = [&](const char *key, const std::string &split,
                        const std::string &depth) {
      const std::string own = (fa == "depth") ? depth : split;
      const std::string v = named(key) ? pin->GetString("rad_vet",key) : own;
      if ((v != split && v != depth) || (fan && v != own)) {
        RadVetFatal(std::string("<rad_vet>/") + key + " (old name) = " + split + " | " +
                    depth + ", with face_average = " + fa + " only " + own);
      }
      return v == depth;
    };
    cln_foar = by_depth("face_opacity_x1", "harmonic", "arithmetic");
    cln_pld = by_depth("face_pressure_lat", "mean", "depth");
    cln_rld = (fa == "depth");   // (the rays' flux at lateral faces: no old name)
    // face_surface (read only when named): an opaque cell shines into thin gas from its
    // surface, not from its centre (SurfaceFace)
    if (named("face_surface")) cln_fsf = pin->GetBoolean("rad_vet","face_surface");
    // cone_residual (default true): the budget solve takes an E row near the cone below
    // its margin E - |F|/c, so the write-back keeps E >= |F|/c (SolveBiCGStab)
    cln_ccau = pin->GetOrAddBoolean("rad_vet","cone_residual",true);
    if (cln_fsf && (pmy_pack->pmesh->multilevel || !cln_rld)) {
      RadVetFatal("<rad_vet>/face_surface: only with face_average = depth; not with SMR "
                  "yet");
    }
    // face_donor_both (read only when named): the rays' face flux by depth takes both
    // cells as donors, each by its half range: no jump where the net flux changes sign
    if (named("face_donor_both")) cln_fdb = pin->GetBoolean("rad_vet","face_donor_both");
    if (cln_fdb && !cln_fsf) {
      RadVetFatal("<rad_vet>/face_donor_both: only with face_surface = true");
    }
    // face_closure: trunk (default, USER 12-12) or nda; nda: both-thin faces the trunk's
    // blend, the telegraph (w = 0) elsewhere, a drift towards the rays' face flux by the
    // thick cell's scattered share between thin and thick cells, a face cone (NdaFaces)
    {
      const std::string fcl = pin->GetOrAddString("rad_vet","face_closure","trunk");
      if (fcl != "trunk" && fcl != "nda") {
        RadVetFatal("<rad_vet>/face_closure = trunk | nda");
      }
      cln_nda = (fcl == "nda");
      otab.kcnt = cln_nda;   // the kappa_e guard's split is read only by NdaFaces
    }
    if (cln_nda && cln_fsf) {
      RadVetFatal("<rad_vet>/face_closure = nda: not with face_surface (it replaces it)");
    }
    // nda_wcone: the least blend weight towards the kinetic half range that keeps a face
    // in the cone (NdaWcone); read also under trunk (a deck naming it runs), used by nda
    cln_wcone = pin->GetOrAddBoolean("rad_vet","nda_wcone",true) && cln_nda;
    // nda_one: one face form, no optical-depth classes: every inner face the trunk's w
    // with the half ranges tilted to the rays' face flux (NdaFaces' both-thin form)
    cln_ndaone = pin->GetOrAddBoolean("rad_vet","nda_one",false) && cln_nda;
    cln_raymin = pin->GetOrAddReal("rad_vet","closure_ray_min",1.0e-3);
    // ring_fuse: the live ring's two sets in one sweep (bitwise the two sweeps; a second
    // intensity array)
    cln_rfuse = pin->GetOrAddBoolean("rad_vet","ring_fuse",
                                     fix("ring_fuse", "true", "false"));
    // face_xdonor_freeze (0 off, the default since 12-13: t9 bitwise 0 | 4, bsg as
    // stable, and the held C fixed the converged state): from this pass on the xdonor
    // cross flux C is held
    // (no donor/cap flip between passes)
    cln_xdfz = pin->GetOrAddInteger("rad_vet","face_xdonor_freeze",0);
    if (cln_xdfz == 1) {   // (pass 1's ray build overwrites the held C: its slots lie
                           // over the intensities, MemArenaBind)
      RadVetFatal("<rad_vet>/face_xdonor_freeze = 1: use 0 (off) or >= 2");
    }
    // cubed sphere: the gas phi momentum takes the faces' absorption as its r and theta;
    // the L_z it does not take is booked as the radiation's (LzBook)
    if (pmy_pack->pmesh->use_cubed_sphere) cln_lza = 2;
    cln_lzbook = (cln_lza == 2) || (pmy_pack->pmesh->use_spherical_polar &&
                                    pmy_pack->pmesh->three_d);
    // flux_balance_lat (cubed sphere only): a spherically symmetric P gives the lateral
    // faces no force (CsLat); on, also on a restart without it
    if (cln_lza == 2) {
      cln_latwb = pin->GetOrAddBoolean("rad_vet","flux_balance_lat",
                                       fix("flux_balance_lat", "true", "false"));
      recipe::OldStored(pin, "rad_vet", "flux_balance_lat", "false", "true");
    } else if (pin->DoesParameterExist("rad_vet","flux_balance_lat") &&
               pin->GetBoolean("rad_vet","flux_balance_lat")) {
      std::cout << "### FATAL ERROR: <rad_vet>/flux_balance_lat needs the cubed sphere"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (cln_lzbook) {
      const bool cs = (cln_lza == 2);
      cln_lzpin = pin;
      for (int k1 = 0; k1 < 2; ++k1) {   // a restart file's non-finite value: NOTE, 0
        const std::string key = VetLzKey(pin, cs, k1 == 1);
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
    // 3-D spherical polar: the radiation's x1-face torque, a flux (LzBook, Lz_rflx);
    // its total, K1 and last rate in the restart file
    cln_lzro = cln_lzbook && pmy_pack->pmesh->use_spherical_polar;
    if (cln_lzro && pin->DoesParameterExist("rad_vet", "lz_ledger_rbt")) {
      std::istringstream is(pin->GetString("rad_vet", "lz_ledger_rbt"));
      is >> cln_lzr[0] >> cln_lzr[1] >> cln_lzrf >> cln_lzi[0] >> cln_lzi[1] >> cln_lzif;
    }
    // update_floor_diag N (read when named): prints the terms of the first N cells of
    // each write-back whose E the floor raises (CLEAN WBFDIAG)
    if (pin->DoesParameterExist("rad_vet","update_floor_diag")) {
      cln_wbfdg = pin->GetInteger("rad_vet","update_floor_diag");
    }
    // dbg_nan C (read when named): the opacity task of cycle C reads the table at a NaN T
    // in each MeshBlock's first cell (tests the FATAL of a non-finite read)
    if (pin->DoesParameterExist("rad_vet","dbg_nan")) {
      cln_dbgnan = pin->GetInteger("rad_vet","dbg_nan");
    }
    // dbg_inf C (read when named): the first stage-1 write-back of cycle C gives rank
    // 0's first active cell a non-finite E iterate (tests the non-finite rejection)
    if (pin->DoesParameterExist("rad_vet","dbg_inf")) {
      cln_dbginf = pin->GetInteger("rad_vet","dbg_inf");
    }
    // dbg_reject C (read when named): once in cycle C a value above its bound, in the
    // solve t2s = dbg_reject_at: the L_z of LzSpin's rotation in the write-back, + 10 in
    // FluxConeState, + 20 the write-back's closure (tests the rejections)
    if (pin->DoesParameterExist("rad_vet","dbg_reject")) {
      cln_dbgrej = pin->GetInteger("rad_vet","dbg_reject");
      cln_dbgrej_at = pin->GetOrAddInteger("rad_vet","dbg_reject_at", 2);
    }
    // dbg_cone_state C (read when named): in cycle C (each stage, each attempt) the stored
    // state's first active cell of rank 0 gets F_3 = 2 c E before FluxConeState, so its
    // cut and the rotation's check are exercised where the floors leave no cut
    if (pin->DoesParameterExist("rad_vet","dbg_cone_state")) {
      cln_dbgcone = pin->GetInteger("rad_vet","dbg_cone_state");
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
    // closure_form = extrap1; extrap, extrap2 run as extrap1 (same restart channels);
    // predict, iterate (other channels), eddington, sphere: FATAL
    {std::string cl = pin->GetOrAddString("rad_vet","closure_form","extrap1");
    if (cl == "extrap" || cl == "extrap2") {
      recipe::Rule(pin, "rad_vet", "closure_form", "extrap1");
      pin->SetString("rad_vet", "closure_form", "extrap1");
      cl = "extrap1";
    }
    if (cl.compare("extrap1") != 0) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "<rad_vet>/closure_form = " << cl << ": extrap1 (the rays; "
        << "predict, iterate, extrap2, eddington and sphere were removed)" << std::endl;
      std::exit(EXIT_FAILURE);
    }}
    // verbose (read when named): 0 the CLEAN cycle lines, warnings and events; 1 also
    // the per-solve diagnostics; 2 also the CLEAN PASS line of every pass
    if (pin->DoesParameterExist("rad_vet","verbose")) {
      cln_verbose = pin->GetInteger("rad_vet","verbose");
    }
    // the Newton passes' budget: each row relative to the cell's step budget (sum of its
    // gross terms), tolerance newton_conv_kappa x the step's time-error estimate within
    // [newton_tol, newton_conv_max], Eisenstat-Walker BiCGStab in that norm (max norm);
    // the closure pass to 0.1 newton_conv_max
    cln_bkap = pin->GetOrAddReal("rad_vet","newton_conv_kappa",1.0);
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
      cln_steady_n = pin->GetOrAddInteger("rad_vet","steady_n",
          static_cast<int>(eqk("star_ic_equil_relax_n", heq ? 40.0 : 50.0)));
      cln_steady_dtfac = pin->GetOrAddReal("rad_vet","steady_dtfac",
                                           eqk("star_ic_equil_dtfac", 1.0e6));
      cln_steady_tol = pin->GetOrAddReal("rad_vet","steady_tol",1.0e-11);
    }
  }
}

}  // namespace radvet
