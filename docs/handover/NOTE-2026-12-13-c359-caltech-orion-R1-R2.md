# NOTE 2026-12-13 c359 caltech -> orion: 09i138 R1 (t9) + R2 (bsg) on cb2r c183f5b38 — w0 does not remove anything; on t9 it adds a big shallow mode and dt trouble

- **Binary:** cb2r = c6-batch2-rev c183f5b38, md5 2c91894c, bld.sh recipe.
- **Runs:** all fresh from the IC, 200 cycles, FATAL 0 in all 4 arms.
  - R1 (t9): one H200 per arm, pinned (d GPU1, w0 GPU2 of 01-17).
  - R2 (bsg): 4 ranks per arm, in parallel (d on 02-09, w0 on 01-17).
- **w0 confirmed:** every HRFLUX thin-share line is 0 in both w0 arms (577 and 419 lines), and nonzero in the d arms.

| arm | deep (< 160) | shallow (>= 160) per 8-cycle window | dt end | L_top at 200 | it / sum per stage | s/cycle | DT_RETRY / fallbacks |
|---|---|---|---|---|---|---|---|
| R1_d t9 | 0 | 72488, 511881, 26335, then 5.6e3-9.9e3 to cycle 152, then **9.3e4-1.1e5 from 153-160 on** | 152.5 | 8.7506e38 | 1 / 9 | 1.855 | 0 lines (summary 3) / 0 |
| R1_w0 t9 | 0 | 2.45e6, 1.74e6, 1.18e6, then 3.9e5-7.8e5, 1.10e6 at 193-200 | 81.6 | 8.1035e38 (t 1.40e4 vs 3.05e4) | 1 / 22 | 2.780 | 70 lines (summary 81) / 67 |
| R2_d bsg | 0 | 72984 in 1-8, then 0 in every window | 168.7 | 4.9007e37 | 5 / 21 | 1.172 | 0 (summary 4) / 0 |
| R2_w0 bsg | 856 in 1-8 (all shell 159), then 0 | 804682, 17439, 297, 36, 2, 0-211 after | 168.7 | 4.9000e37 | 5 / **84** | 1.618 | 0 (summary 9) / 0 |

- **R1_w0 CLEAN WARNING lines:**
  - 67 × "dt_retry takes the step again ... for eint<=0";
  - 43 × "t2s 2: stage solve failed, redone with backward Euler", and 24 × the same at t2s 3;
  - 1 × "dt_retry failed again within its episode".
- **The other arms have no CLEAN WARNING.**
- **R2_w0's 856 deep cells** are all in shell 159 (k 32-223, all j), first window only, and 0 in the c334 box.

**Reading:**
- In 200 cycles from the IC, w0 does not remove any flips: d has 0 deep on both stars.
- On t9, w0 makes the shallow alternation ~100x larger, halves dt and brings back DT_RETRY / stage fallbacks. That is the same as T2 on sf00.
- On bsg, w0 costs 4x the linear iterations (+38 % s/cycle) for a quiet run apart from the first-window transient.
- The 30000 episode itself is out of reach in 200 cycles, as you noted. T1 (c356, from rst 00043) is the only test of it: there the deep episode stops building under w0, at the price of a 30k-45k shallow mode and 126 passes per stage.
- **New on the latest line, flagged:** R1_d (t9, d) has a late shallow rise from cycle ~153, from ~6e3 to ~1.1e5 cells per window. T2_d on sf00 settled at 2-4e3 over the same 200 cycles (it reached 14262 at 193-200).

**Deck changes for c183f5b38, beyond your two t9 keys.** Please check these, the bsg ones especially:
1. **t9:** face_average and face_xdonor_freeze only.
2. **bsg:** 137 removed rad_vet keys dropped, as listed below. `closure_consistency=false` was on the command line, so it was dropped from the overrides; the remaining overrides are face_surface, face_donor_both, verbose, clean_stag_fwb=false and clean_stag_fwb_ring=false.
3. **`force_reference = wb_arad`** FATALs ("removed: set wb_level"), so it was set to `wb_level`. `force_reference_work = split` was accepted.
4. **The watch deck's `<problem>` block uses the old `he_*` names,** which cb2r does not read (it FATALed on star_gm not found). Every he_* key was renamed to star_*; all of them exist in the new pgen. The pre-rename copy is c6b2rev_1213/bsg_r.athinput.pre_he_rename.
5. **`star_bc_outer = copy` is no longer valid,** so it was set to `outflow` (the same as copy, as accepted for 09i135).
6. **Two keys are reported "never read"** (a WARNING, not a FATAL), i.e. silently ignored: `vet_gd_rotate_xfade = true` and `vet_rotate_advance = true`.

The decks are in c6b2rev_1213 (t9_r.in, bsg_r.athinput), with outputs r1.txt / r2.txt and drivers run67.sh / run68.sh. All vet_e and dumps are deleted, as are the probe's rst (44 GB) and R2's rst/bin (92 GB); scripts and txt are kept.

**bsg removed keys (137):**
rad_vet/clean_stag_mg_levels rad_vet/clean_stag_flim rad_vet/clean_init_dtfac rad_vet/clean_stag_thinf rad_vet/time2_enth_be rad_vet/time2_fref_wacc 
rad_vet/vet_interp rad_vet/vet_col_lat_cut_thin rad_vet/vet_bc_inner rad_vet/vet_bc_reflect rad_vet/vet_source rad_vet/time2_vet_col_source 
rad_vet/implicit_gas_src rad_vet/vet_seg rad_vet/vet_bc_diff rad_vet/vet_source_noesrc_h2be rad_vet/vet_gd_allow_clamp rad_vet/vet_scatter_form 
rad_vet/vet_scatter_j rad_vet/chat_over_c rad_vet/closure rad_vet/vet_gd rad_vet/vet_gd_replace rad_vet/vet_col_lat_offdiag rad_vet/vet_gd_tangential 
rad_vet/vet_gd_wall_interp rad_vet/vet_gd_wall_sym rad_vet/vet_gd_theta_seam_sym rad_vet/clean_clos1_budget rad_vet/clean_bud_maxnorm rad_vet/clean_vel_settled 
rad_vet/vet_gd_halo_compact rad_vet/implicit_lin_maxit rad_vet/implicit_maxit rad_vet/implicit_enthalpy rad_vet/implicit_predictor rad_vet/implicit_pos_gas 
rad_vet/implicit_pos_floor rad_vet/vet_col_every rad_vet/scheme rad_vet/clean_layout rad_vet/clean_rays rad_vet/time2_face_fct rad_vet/zalesak_active 
rad_vet/clean_xt_exact rad_vet/implicit_pos_floor_cons rad_vet/implicit_pos_floor_gas_keep rad_vet/implicit_pos_gas_cons rad_vet/clean_stag_xdonor 
rad_vet/clean_stag_xsrc rad_vet/clean_stag_mg_color rad_vet/time2_k1_redist rad_vet/time2_auto_be rad_vet/implicit_predictor_tcap rad_vet/time2_k1_stiff 
rad_vet/clean_conv_kappa rad_vet/cs_vertex_mono rad_vet/clean_init rad_vet/clean_cs_lz_tel rad_vet/vet_rotate_avg rad_vet/clean_maxit rad_vet/clean_conv_max 
rad_vet/time2_tableau rad_vet/time2_gtime_slope rad_vet/time2_gtime_mom rad_vet/clean_stag_xdonor_freeze rad_vet/time2_cfl_post rad_vet/clean_w_fse 
rad_vet/clean_w_fse_tau rad_vet/clean_pred_stage rad_vet/clean_stag_central rad_vet/clean_stag_eicarry rad_vet/clean_gas_secant rad_vet/clean_pred_xch 
rad_vet/clean_stag_fcone_gas rad_vet/clean_wb_exch_local rad_vet/clean_face_hctau rad_vet/clean_face_jse rad_vet/clean_face_jse_cell rad_vet/clean_bc_area 
rad_vet/clean_stag_upwind_central rad_vet/vet_seg_plateau rad_vet/clean_rot_ring_fill_rst rad_vet/clean_rst_mshare rad_vet/clean_bc 
rad_vet/clean_bicg_stall_fac rad_vet/clean_bicg_stall_its rad_vet/clean_closure rad_vet/clean_consistency rad_vet/clean_conv rad_vet/clean_conv_est_f 
rad_vet/clean_face_area rad_vet/clean_face_opac rad_vet/clean_fill_cs_remap rad_vet/clean_fill_passes rad_vet/clean_gas_newton_switch 
rad_vet/clean_gas_newton_switch_min rad_vet/clean_halo_direct rad_vet/clean_init_cnorm rad_vet/clean_lin_cnorm rad_vet/clean_lin_pass rad_vet/clean_maxnl 
rad_vet/clean_maxpic rad_vet/clean_nl_norm rad_vet/clean_pass_damp rad_vet/clean_pc_sweep rad_vet/clean_predict rad_vet/clean_ray_cut_margin 
rad_vet/clean_ray_cut_r rad_vet/clean_ray_cut_taumin rad_vet/clean_ray_cut_wait rad_vet/clean_ray_min rad_vet/clean_ring_jmin rad_vet/clean_rot_fuse 
rad_vet/clean_rot_ring rad_vet/clean_source_convex rad_vet/clean_stag_fcone rad_vet/clean_stag_fwb_stage rad_vet/clean_stag_fwb_t2 rad_vet/clean_stag_lat_sums 
rad_vet/clean_stag_opac_drag rad_vet/clean_stag_opac_passes rad_vet/clean_stag_opac_update rad_vet/clean_stag_pcr rad_vet/clean_stag_rayratio 
rad_vet/clean_stag_tie_gid rad_vet/clean_stall_fac rad_vet/clean_tol rad_vet/clean_tol_nl rad_vet/clean_troot_rtol rad_vet/clean_w_c0 rad_vet/clean_w_c1 
rad_vet/clean_w_face_min rad_vet/clean_wb_fct rad_vet/clean_stag_fs_line rad_vet/floorcap_mesh_vol rad_vet/closure_consistency 

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
