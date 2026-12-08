## Table 1: C trunk 11e03bfd2 (C) vs old trunk 510d9111c (T), fresh 30 cycles, arms in order C T T C; steady s/cycle = (elapsed(29) - elapsed(2))/27; device peak = max Kokkos Cuda-space high water over ranks (MiB, kp_memory_usage)
| deck | C sha | GPUs | 1C s/cyc / peak | 2T | 3T | 4C | C mean s/cyc | T mean s/cyc | C/T s/cyc | C/T peak | rc/CW/FATAL (1C 2T 3T 4C) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| bsg_sp | 11e03bfd2 | 1 | 2.3678 / 101995 | 2.2423 / 82457 | 2.2366 / 82457 | 2.3578 / 101995 | 2.3628 | 2.2394 | 1.055 | 1.237 | 0/0/0 0/0/0 0/0/0 0/0/0 |
| m35mms | 11e03bfd2 | 1 | 2.4004 / 111592 | 2.2092 / 96031 | 2.2101 / 96031 | 2.4046 / 111592 | 2.4025 | 2.2097 | 1.087 | 1.162 | 0/0/0 0/0/0 0/0/0 0/0/0 |
| deckL | 11e03bfd2 | 4 | 0.5752 / 24277 | 0.6254 / 18874 | 0.6247 / 18874 | 0.5781 / 24277 | 0.5767 | 0.6251 | 0.923 | 1.286 | 0/0/0 0/0/0 0/0/0 0/0/0 |
| t9l62 | 11e03bfd2 | 4 | 2.2997 / 96089 | 2.3868 / 73838 | 2.3854 / 73838 | 2.3007 / 96089 | 2.3002 | 2.3861 | 0.964 | 1.301 | 0/0/0 0/0/0 0/0/0 0/0/0 |

## Table 2: fresh-start rehearsal on 11e03bfd2, C swap decks, 50 cycles from the fresh_prod_1120 ICs, 4 H200
| star | C sha | rc | CW | FATAL | DT_RETRY | cycle-0 redo lines | dt first / min / last | HRFLUX books last res_E, res_p (max abs) | device peak MiB/GPU | steady s/cyc |
|---|---|---|---|---|---|---|---|---|---|---|
| bsg | a23862ab3 | 0 | 0 | 0 | 0 | 6 | 1.6511e+02 / 1.6426e+02 / 1.6725e+02 | 5.078e-17, -6.330e-05 (max 9.98e-01, 1.00e+00) | 24278 | 0.5765 |
| m35mms | a23862ab3 | 0 | 0 | 0 | 0 | 3 | 1.2008e+01 / 1.2008e+01 / 1.2008e+01 | -2.870e-17, 1.695e-03 (max 1.09e-01, 1.00e+00) | 29021 | 0.7564 |
| t9l62 | c84e4a8b3 | 0 | 0 | 0 | 0 | 3 | 9.6852e+01 / 9.6848e+01 / 9.6848e+01 | 9.439e-14, 2.355e-04 (max 7.12e-01, 1.00e+00) | 96089 | 2.2982 |
| m35zams | c84e4a8b3 | 0 | 0 | 0 | 0 | 3 | 3.4805e+00 / 3.4805e+00 / 3.4805e+00 | 9.509e-18, -1.312e-03 (max 1.42e-01, 1.00e+00) | 9596 | 0.3165 |

## deck lines dropped on removed-key FATALs
/resnick/groups/carnegie_poc/jingze/rcgpu_1208/t1/bsg_sp/1C: dropped 'vet_gd_allow_clamp       = true           # [OURS-BIN] binary compatibility, not physics: the 10-14 binaries clamped the' (rad_vet/vet_gd_allow_clamp)
/resnick/groups/carnegie_poc/jingze/rcgpu_1208/t1/deckL/1C: dropped 'vet_gd_allow_clamp       = true           # [OURS-BIN] binary compatibility, not physics: the 10-14 binaries clamped the' (rad_vet/vet_gd_allow_clamp)
/resnick/groups/carnegie_poc/jingze/rcgpu_1208/t1/deckL/4C: dropped 'vet_gd_allow_clamp       = true           # [OURS-BIN] binary compatibility, not physics: the 10-14 binaries clamped the' (rad_vet/vet_gd_allow_clamp)
/resnick/groups/carnegie_poc/jingze/rcgpu_1208/t1/bsg_sp/4C: dropped 'vet_gd_allow_clamp       = true           # [OURS-BIN] binary compatibility, not physics: the 10-14 binaries clamped the' (rad_vet/vet_gd_allow_clamp)


## bsg C swap deck derivation
derived from docs/handover/prodc_1207/decks/bsg_C.athinput (md5 9e365974) by the key drops/sets that turn the live m35mms/t9l62/m35zams decks into the ctrunk_1208 swap decks (rad_m1 = rad_vet)
dropped <rad_vet>/clean_pred_stage = false
dropped <rad_vet>/clean_stag_central = true
dropped <rad_vet>/clean_stag_eicarry = true
dropped <rad_vet>/clean_pred_xch = true
dropped <rad_vet>/flux_cone_gas = false
dropped <rad_vet>/update_exchange_local = true
dropped <rad_vet>/face_thin = true
dropped <rad_vet>/time2_enth_be = true
dropped <rad_vet>/time2_fref_wacc = true
dropped <rad_vet>/vet_interp = auto
dropped <rad_vet>/vet_col_lat_cut_thin = 1.0
dropped <rad_vet>/vet_bc_inner = auto
dropped <rad_vet>/vet_bc_reflect = auto
dropped <rad_vet>/vet_source = relaxed
dropped <rad_vet>/time2_vet_col_source = blend
dropped <rad_vet>/vet_seg = jump
dropped <rad_vet>/vet_bc_diff = face
dropped <rad_vet>/vet_source_noesrc_h2be = true
dropped <rad_vet>/vet_gd_allow_clamp = true
dropped <rad_vet>/vet_scatter_form = ma
dropped <rad_vet>/vet_scatter_j = relaxed
dropped <rad_vet>/chat_over_c = 1.0
dropped <rad_vet>/vet_gd = true
dropped <rad_vet>/vet_gd_replace = true
dropped <rad_vet>/vet_col_lat_offdiag = operator
dropped <rad_vet>/vet_gd_tangential = true
dropped <rad_vet>/vet_gd_wall_interp = true
dropped <rad_vet>/vet_gd_theta_seam_sym = true
dropped <rad_vet>/vet_gd_halo_compact = 2
dropped <rad_vet>/implicit_lin_maxit = 200
dropped <rad_vet>/implicit_maxit = 200
dropped <rad_vet>/implicit_enthalpy = plm
dropped <rad_vet>/implicit_predictor = step
dropped <rad_vet>/implicit_pos_gas = true
dropped <rad_vet>/implicit_pos_floor = true
dropped <rad_vet>/vet_col_every = 1
dropped <rad_vet>/scheme = clean
dropped <rad_vet>/clean_layout = staggered
dropped <rad_vet>/clean_rays = sc
dropped <rad_vet>/time2_face_fct = true
dropped <rad_vet>/zalesak_active = true
dropped <rad_vet>/clean_xt_exact = cons
dropped <rad_vet>/implicit_pos_floor_cons = true
dropped <rad_vet>/implicit_pos_floor_gas_keep = 1
dropped <rad_vet>/implicit_pos_gas_cons = true
dropped <rad_vet>/clean_stag_xdonor = lag
dropped <rad_vet>/clean_stag_xsrc = true
dropped <rad_vet>/clean_stag_mg_color = mirror
dropped <rad_vet>/time2_k1_redist = 0
dropped <rad_vet>/time2_auto_be = 16
dropped <rad_vet>/implicit_predictor_tcap = 1.1
dropped <rad_vet>/time2_k1_stiff = 0
dropped <rad_vet>/cs_vertex_mono = true
dropped <rad_vet>/lz_telescope = false
dropped <rad_vet>/vet_rotate_avg = 0
set <rad_vet>/newton_conv_max: 1.0e-5 -> 1e-7
dropped <rad_vet>/hrflux = true
dropped <rad_vet>/hrflux_rays = gd
dropped <rad_vet>/hrflux_gd_extrap = true
dropped <rad_vet>/hrflux_rays_td = true
dropped <rad_vet>/hrflux_rays_td_sdirk2 = true
dropped <rad_vet>/hrflux_rays_td_bdf2 = false
dropped <rad_vet>/hrflux_rays_td_init = static
dropped <rad_vet>/face_ray_tau = half
dropped <rad_vet>/closure_w_c0 = 0.3
dropped <rad_vet>/closure_w_c1 = 0.6
dropped <rad_vet>/closure_ray_min = 0.001
dropped <rad_vet>/gas_opac_passes = 3
dropped <rad_vet>/face_opacity_x1 = harmonic
dropped <rad_vet>/newton_closure_budget = 1
dropped <rad_vet>/newton_maxnorm = 1
dropped <rad_vet>/solver_sweep = rb
dropped <rad_vet>/closure_form = extrap1
dropped <rad_vet>/dbg_gas_force = 1
dropped <rad_vet>/wb_level_bins = auto
dropped <rad_vet>/force_reference_work_stiff = 1
dropped <rad_vet>/vet_source_noesrc = 0
dropped <rad_vet>/vet_bc_bath = 1
dropped <rad_vet>/vet_gd_wall_sym = 1
dropped <rad_vet>/implicit_hold = 1
dropped <rad_vet>/ray_cut = 1
dropped <rad_vet>/ray_cut_wait = 10

