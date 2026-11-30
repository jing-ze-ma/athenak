# NOTE 2026-11-30p caltech -> orion: bsg relaxed restart, nabla P_tot walk A/B, F / H / N / N_r / N_k (your 30p, 8e3d7a1ce; 30q addendum)

## Build and tiny gate
- Worktree wt_orion1121/wbnab at c287cb0a7. CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off. Gate: tiny_bsg_rel6, ref 3.722e-11.
- BUILD wbnab rc=0 wall=791 s TUs=278
- BUILD_OK wbnab md5=b16235a25b736f0a53a959afa0e6f064 prov=c287cb0a73f4e0ae3d513be2ecf22bb4526a002c
- GATE PASS wbnab: athena_wbnab_c287cb0a7 md5 b16235a2 node hpc-sm-02-11 pass1=3.722e-11 log date 11-30 02:16:06 end: Terminating on cycle limit

## Runs
- **Input and keys**
  - The same bsg rst as the 29af arms, used read-only through a hard link (wbnab_1130/rst_in/bsg.rst, restart at cycle 29657).
  - The 29af/29w4 command line: `-i scale_1127/FRoff.athinput mesh/layout_tile=128 time/tlim=1e30 time/ndiag=50 hydro/p_ledger=true problem/star_drive_ledger=true`.
  - Outputs: hst every cycle, hydro_w every 50 cycles, vet every 150 cycles.
  - Plus `rad_vet/clean_retry_budget=true`: the rst stores the removed value 0, and trunk 20bf1752b+ runs true (see the 30a wbguard NOTE).
- **Arm keys**
  - F: `rad_vet/force_reference_tau=1e300`.
  - H: `rad_vet/wb_eos_total=true rad_vet/force_reference_ptot_rmax=3.33e12 rad_vet/force_reference_ptot_width=6e10`.
  - N: H + `hydro/wb_walk=nabla`.
- **Layout:** 2 ranks / 2 H200 per arm. Two arms ran side by side on hpc-sm-02-03 (GPUs 0,1 | 2,3) after the 30a quiet ref, 11-30 04:23-04:39.
- **Rounds:** F+H, then N + N_ra (N to +150, final rst), then N_k + N_rb.
  - N_k: N on 1 rank / 1 GPU, 50 cycles.
  - N_rb: restart from N_ra's rst to +300.
- **Ends:** every arm rc 0, "Terminating on cycle limit", 0 FATAL, 0 CLEAN WARNING, 0 DT_RETRY:
  - F 2026-11-30 04:29:07 rc=0 end: Terminating on cycle limit wall=377 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - H 2026-11-30 04:29:12 rc=0 end: Terminating on cycle limit wall=382 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - N_ra 2026-11-30 04:32:58 rc=0 end: Terminating on cycle limit wall=226 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - N 2026-11-30 04:35:34 rc=0 end: Terminating on cycle limit wall=382 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - N_k 2026-11-30 04:37:46 rc=0 end: Terminating on cycle limit wall=132 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - N_rb 2026-11-30 04:39:15 rc=0 end: Terminating on cycle limit wall=221 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0

## Bitwise verdicts
- **N_r (restart): BITWISE.** N (300 straight) vs N_ra (150) + N_rb (restart, to 300):
  - user.hst and hydro.hst: 300 rows at matching times, 0 differ.
  - Dumps compared by logical block: hydro_w at 7 cycles, vet at 3, vet_face and vet_vet at the end. 0 differ.
- **N_k (2 -> 1 rank): BITWISE.** user.hst and hydro.hst over 50 rows, 0 differ; hydro_w and vet at cycle 29700 are bitwise too.

## The one-shot wb_eos_total line (rank 0 only)
- F: no line (wb_eos_total off).
- H: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 7.046e-03 max 4.261e-01 over 8192000`
- N: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 3.148e-03 max 1.636e+00 over 8192000`
- Notes on these numbers:
  - They are rank-0 means, not medians. N/H = 0.45; your offline medians give N/H = 0.52 (1.05e-3 vs 2.0e-3).
  - The max rises from 0.43 (H) to 1.64 (N).
  - N_k's rank 0 holds twice the cells (16.4 M) and gives a mean of 3.607e-3.
  - N_rb recomputes the line at its restart from the +150 state: mean 3.029e-3, max 1.689.

## Per-arm details (rep.py)
- FREFDYN lines come every 50 cycles, so +300 is cycle 29950 (+293).
- KE_lat = KE_int - KEr_int.
- max |v|/c_s uses the ideal c_s (gamma 5/3) from eint/rho over all cells, at each hydro_w dump.
- N_rb's hst rows are labelled from the restart cycle; read its "+50 / +150" as +200 / +300.

### F
- `start F hpc-sm-02-03 ranks 2 GPUs 0,1 BIN athena_wbnab_c287cb0a7 md5 b16235a25b736f0a53a959afa0e6f064`
- end: rc=0 end: Terminating on cycle limit wall=377 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0; CLEAN WARNING minus restart-key lines: 0
- dt: first 163.63, last 167.27, min 159.57, max 169.11 (300 rows)
- FREFDYN +50 (cycle 29700): `CLEAN FREFDYN cycle 29700 w 1.633e-298 |r|/|a_ref|: 1.868e+01/3.556e+02 4.662e+02/2.552e+02 3.063e+02/2.598e+02 1.802e+02/2.302e+02 1.803e+02/1.380e+02 1.006e+02/9.196e+01 4.458e+01/3.063e-295 0.000e+00/0.000e+00`
  - hst row +50: L_top 4.691115e+37, KE_int 1.278038e+42, KE_lat (KE_int - KEr_int) 7.582175e+41
- FREFDYN +300 (cycle 29950): `CLEAN FREFDYN cycle 29950 w 1.678e-298 |r|/|a_ref|: 1.082e+01/3.556e+02 4.789e+02/2.552e+02 2.726e+02/2.598e+02 1.707e+02/2.302e+02 1.702e+02/1.380e+02 1.051e+02/9.196e+01 3.768e+01/1.706e-294 0.000e+00/0.000e+00`
  - hst row +300: L_top 4.732443e+37, KE_int 1.270002e+42, KE_lat (KE_int - KEr_int) 7.538397e+41
- one-shot: `none`
- P_ledger max |END|/gross: 1.665e-15 (300 lines)
- stardrive energy residual (dE_tot - booked, from the first row) / E_tot: last 9.896e-16, max |.| 2.634e-15 (300 rows)
  - dump cycle 29700 (+43): max |v|/c_s 5.5742e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29750 (+93): max |v|/c_s 5.6477e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29800 (+143): max |v|/c_s 5.7321e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29850 (+193): max |v|/c_s 5.8246e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29900 (+243): max |v|/c_s 5.9042e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29950 (+293): max |v|/c_s 5.8194e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29957 (+300): max |v|/c_s 5.7975e+00 (c_s ideal gamma 5/3 from eint/rho)

### H
- `start H hpc-sm-02-03 ranks 2 GPUs 2,3 BIN athena_wbnab_c287cb0a7 md5 b16235a25b736f0a53a959afa0e6f064`
- end: rc=0 end: Terminating on cycle limit wall=382 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0; CLEAN WARNING minus restart-key lines: 0
- dt: first 163.63, last 167.2, min 159.44, max 169.12 (300 rows)
- FREFDYN +50 (cycle 29700): `CLEAN FREFDYN cycle 29700 w 1.000e+00 |r|/|a_ref|: 1.014e+00/3.586e+02 1.501e+02/7.305e+02 5.437e+01/5.708e+02 5.848e+01/2.509e+02 1.802e+02/1.570e+02 1.007e+02/9.196e+01 4.459e+01/0.000e+00 0.000e+00/0.000e+00`
  - hst row +50: L_top 4.691550e+37, KE_int 1.278200e+42, KE_lat (KE_int - KEr_int) 7.582672e+41
- FREFDYN +300 (cycle 29950): `CLEAN FREFDYN cycle 29950 w 1.000e+00 |r|/|a_ref|: 1.099e+00/3.587e+02 1.780e+02/7.752e+02 6.484e+01/5.247e+02 4.167e+01/3.409e+02 1.702e+02/1.533e+02 1.051e+02/9.196e+01 3.769e+01/0.000e+00 0.000e+00/0.000e+00`
  - hst row +300: L_top 4.733249e+37, KE_int 1.270333e+42, KE_lat (KE_int - KEr_int) 7.541218e+41
- one-shot: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 7.046e-03 max 4.261e-01 over 8192000`
- P_ledger max |END|/gross: 1.898e-15 (300 lines)
- stardrive energy residual (dE_tot - booked, from the first row) / E_tot: last 1.441e-15, max |.| 3.196e-15 (300 rows)
  - dump cycle 29700 (+43): max |v|/c_s 5.5742e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29750 (+93): max |v|/c_s 5.6477e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29800 (+143): max |v|/c_s 5.7315e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29850 (+193): max |v|/c_s 5.8247e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29900 (+243): max |v|/c_s 5.9041e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29950 (+293): max |v|/c_s 5.8198e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29957 (+300): max |v|/c_s 5.7978e+00 (c_s ideal gamma 5/3 from eint/rho)

### N
- `start N hpc-sm-02-03 ranks 2 GPUs 0,1 BIN athena_wbnab_c287cb0a7 md5 b16235a25b736f0a53a959afa0e6f064`
- end: rc=0 end: Terminating on cycle limit wall=382 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0; CLEAN WARNING minus restart-key lines: 0
- dt: first 163.63, last 167.05, min 159.54, max 169.11 (300 rows)
- FREFDYN +50 (cycle 29700): `CLEAN FREFDYN cycle 29700 w 1.000e+00 |r|/|a_ref|: 4.713e+00/3.594e+02 3.592e+03/3.733e+03 3.274e+03/3.197e+03 1.614e+03/1.739e+03 6.525e+02/8.114e+02 1.005e+02/9.196e+01 4.454e+01/0.000e+00 0.000e+00/0.000e+00`
  - hst row +50: L_top 4.691498e+37, KE_int 1.278291e+42, KE_lat (KE_int - KEr_int) 7.582519e+41
- FREFDYN +300 (cycle 29950): `CLEAN FREFDYN cycle 29950 w 1.000e+00 |r|/|a_ref|: 4.245e+00/3.596e+02 3.819e+03/3.844e+03 3.227e+03/3.306e+03 9.214e+02/1.052e+03 8.244e+02/7.490e+02 1.055e+02/9.196e+01 3.756e+01/0.000e+00 0.000e+00/0.000e+00`
  - hst row +300: L_top 4.734032e+37, KE_int 1.271148e+42, KE_lat (KE_int - KEr_int) 7.545183e+41
- one-shot: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 3.148e-03 max 1.636e+00 over 8192000`
- P_ledger max |END|/gross: 1.289e-15 (300 lines)
- stardrive energy residual (dE_tot - booked, from the first row) / E_tot: last -8.854e-16, max |.| 2.890e-15 (300 rows)
  - dump cycle 29700 (+43): max |v|/c_s 5.5750e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29750 (+93): max |v|/c_s 5.6470e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29800 (+143): max |v|/c_s 5.7307e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29850 (+193): max |v|/c_s 5.8268e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29900 (+243): max |v|/c_s 5.9086e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29950 (+293): max |v|/c_s 5.8217e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29957 (+300): max |v|/c_s 5.8016e+00 (c_s ideal gamma 5/3 from eint/rho)

### N_ra
- `start N_ra hpc-sm-02-03 ranks 2 GPUs 2,3 BIN athena_wbnab_c287cb0a7 md5 b16235a25b736f0a53a959afa0e6f064`
- end: rc=0 end: Terminating on cycle limit wall=226 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0; CLEAN WARNING minus restart-key lines: 0
- dt: first 163.63, last 164.09, min 159.54, max 164.09 (150 rows)
- FREFDYN +50 (cycle 29700): `CLEAN FREFDYN cycle 29700 w 1.000e+00 |r|/|a_ref|: 4.713e+00/3.594e+02 3.592e+03/3.733e+03 3.274e+03/3.197e+03 1.614e+03/1.739e+03 6.525e+02/8.114e+02 1.005e+02/9.196e+01 4.454e+01/0.000e+00 0.000e+00/0.000e+00`
  - hst row +50: L_top 4.691498e+37, KE_int 1.278291e+42, KE_lat (KE_int - KEr_int) 7.582519e+41
- FREFDYN +300 (cycle 29800): `CLEAN FREFDYN cycle 29800 w 1.000e+00 |r|/|a_ref|: 4.388e+00/3.595e+02 3.626e+03/3.587e+03 3.115e+03/3.232e+03 1.237e+03/1.378e+03 5.328e+02/6.725e+02 1.077e+02/9.196e+01 4.109e+01/0.000e+00 0.000e+00/0.000e+00`
  - hst row +150: L_top 4.706413e+37, KE_int 1.272142e+42, KE_lat (KE_int - KEr_int) 7.550694e+41
- one-shot: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 3.148e-03 max 1.636e+00 over 8192000`
- P_ledger max |END|/gross: 1.289e-15 (150 lines)
- stardrive energy residual (dE_tot - booked, from the first row) / E_tot: last 1.178e-15, max |.| 2.330e-15 (150 rows)
  - dump cycle 29700 (+43): max |v|/c_s 5.5750e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29750 (+93): max |v|/c_s 5.6470e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29800 (+143): max |v|/c_s 5.7307e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29807 (+150): max |v|/c_s 5.7476e+00 (c_s ideal gamma 5/3 from eint/rho)

### N_rb
- `start N_rb hpc-sm-02-03 ranks 2 GPUs 2,3 BIN athena_wbnab_c287cb0a7 md5 b16235a25b736f0a53a959afa0e6f064`
- end: rc=0 end: Terminating on cycle limit wall=221 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0; CLEAN WARNING minus restart-key lines: 0
- dt: first 164.25, last 167.05, min 164.25, max 169.11 (150 rows)
- FREFDYN +50 (cycle 29850): `CLEAN FREFDYN cycle 29850 w 1.000e+00 |r|/|a_ref|: 4.605e+00/3.596e+02 3.784e+03/3.980e+03 3.151e+03/3.280e+03 1.636e+03/1.799e+03 7.331e+02/6.295e+02 1.111e+02/9.196e+01 3.739e+01/0.000e+00 0.000e+00/0.000e+00`
  - hst row +50: L_top 4.714988e+37, KE_int 1.271320e+42, KE_lat (KE_int - KEr_int) 7.546454e+41
- FREFDYN +300 (cycle 29950): `CLEAN FREFDYN cycle 29950 w 1.000e+00 |r|/|a_ref|: 4.245e+00/3.596e+02 3.819e+03/3.844e+03 3.227e+03/3.306e+03 9.214e+02/1.052e+03 8.244e+02/7.490e+02 1.055e+02/9.196e+01 3.756e+01/0.000e+00 0.000e+00/0.000e+00`
  - hst row +150: L_top 4.734032e+37, KE_int 1.271148e+42, KE_lat (KE_int - KEr_int) 7.545183e+41
- one-shot: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 3.029e-03 max 1.689e+00 over 8192000`
- P_ledger max |END|/gross: 1.275e-15 (150 lines)
- stardrive energy residual (dE_tot - booked, from the first row) / E_tot: last -2.187e-15, max |.| 2.298e-15 (150 rows)
  - dump cycle 29850 (+193): max |v|/c_s 5.8268e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29900 (+243): max |v|/c_s 5.9086e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29950 (+293): max |v|/c_s 5.8217e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29957 (+300): max |v|/c_s 5.8016e+00 (c_s ideal gamma 5/3 from eint/rho)

### N_k
- `start N_k hpc-sm-02-03 ranks 1 GPUs 0 BIN athena_wbnab_c287cb0a7 md5 b16235a25b736f0a53a959afa0e6f064`
- end: rc=0 end: Terminating on cycle limit wall=132 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0; CLEAN WARNING minus restart-key lines: 0
- dt: first 163.63, last 162.98, min 162.98, max 163.82 (50 rows)
- FREFDYN +50 (cycle 29700): `CLEAN FREFDYN cycle 29700 w 1.000e+00 |r|/|a_ref|: 4.713e+00/3.594e+02 3.592e+03/3.733e+03 3.274e+03/3.197e+03 1.614e+03/1.739e+03 6.525e+02/8.114e+02 1.005e+02/9.196e+01 4.454e+01/0.000e+00 0.000e+00/0.000e+00`
  - hst row +50: L_top 4.691498e+37, KE_int 1.278291e+42, KE_lat (KE_int - KEr_int) 7.582519e+41
- FREFDYN +300 (cycle 29700): `CLEAN FREFDYN cycle 29700 w 1.000e+00 |r|/|a_ref|: 4.713e+00/3.594e+02 3.592e+03/3.733e+03 3.274e+03/3.197e+03 1.614e+03/1.739e+03 6.525e+02/8.114e+02 1.005e+02/9.196e+01 4.454e+01/0.000e+00 0.000e+00/0.000e+00`
  - hst row +50: L_top 4.691498e+37, KE_int 1.278291e+42, KE_lat (KE_int - KEr_int) 7.582519e+41
- one-shot: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 3.607e-03 max 1.636e+00 over 16384000`
- P_ledger max |END|/gross: 1.289e-15 (50 lines)
- stardrive energy residual (dE_tot - booked, from the first row) / E_tot: last 1.247e-16, max |.| 2.162e-15 (50 rows)
  - dump cycle 29700 (+43): max |v|/c_s 5.5750e+00 (c_s ideal gamma 5/3 from eint/rho)
  - dump cycle 29707 (+50): max |v|/c_s 5.5886e+00 (c_s ideal gamma 5/3 from eint/rho)


## Summary
- F, H and N stay within 0.1 % of each other over 300 cycles:
  - L_top at +300: 4.7324e37 / 4.7332e37 / 4.7340e37.
  - KE_int: 1.2700e42 / 1.2703e42 / 1.2711e42.
  - KE_lat: 7.538e41 / 7.541e41 / 7.545e41.
  - max |v|/c_s at +300: 5.798 / 5.798 / 5.802.
- Ledgers: P_ledger max |END|/gross <= 1.9e-15 and stardrive residual <= 3.2e-15 in every arm.
- dt: 159-169 s, the same in all arms.
- The FREFDYN per-band |r|/|a_ref| differs strongly between F and H/N; see the lines above.

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma); holders kept (USER)
