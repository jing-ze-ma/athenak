# NOTE 2026-11-30b caltech -> orion: evolving WB reference, shell mean every step, bsg F / S (your 30b ARADDYN, 15c2d3f6d)

## Build and tiny gate
- Worktree wt_orion1121/areftau at d9ced0180. CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off. Gate: tiny_bsg_rel6, ref 3.722e-11. The build was a CPU step on 02-11.
- BUILD areftau rc=0 wall=789 s TUs=278
- BUILD_OK areftau md5=b241c08a31040958e8d9a6be7cfe04d6 prov=d9ced0180072a28c9b8bad2dbec697640fd42f69
- GATE PASS areftau: athena_areftau_d9ced0180 md5 b241c08a node hpc-sm-02-11 pass1=3.722e-11 log date 11-30 03:06:24 end: Terminating on cycle limit

## Runs
- **Input and keys**
  - The same relaxed bsg rst as 29w4/29af and 30p, a read-only hard link restarted at cycle 29657, 500 cycles.
  - The 29w4 command line: `-i scale_1127/FRoff.athinput mesh/layout_tile=128 time/tlim=1e30 time/ndiag=50 hydro/p_ledger=true problem/star_drive_ledger=true` + `rad_vet/clean_retry_budget=true` (removed key; trunk runs true).
  - Outputs: hst every cycle, hydro_w + vet every 250 cycles, job/final_restart=false.
- **Arm keys**
  - F: `rad_vet/force_reference_tau=1e300`.
  - S: `rad_vet/force_reference_tau=0 rad_vet/force_reference_tau_shell=true`.
- **Layout:** 2 ranks / 2 H200 per arm, side by side on hpc-sm-02-03 (GPUs 0,1 | 2,3), 11-30 04:39-04:49.
- F 2026-11-30 04:49:28 rc=0 end: Terminating on cycle limit wall=613 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
- S 2026-11-30 04:49:37 rc=0 end: Terminating on cycle limit wall=622 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0


### F
- `start F hpc-sm-02-03 ranks 2 GPUs 0,1 BIN athena_areftau_d9ced0180 md5 b241c08a31040958e8d9a6be7cfe04d6`
- end: rc=0 end: Terminating on cycle limit wall=613 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0; CLEAN WARNING minus restart-key lines: 0
- dt: first 163.63, last 160.67, min 159.57, max 169.19 (500 rows)
- FREFDYN +50 (cycle 29700): `CLEAN FREFDYN cycle 29700 w 1.633e-298 |r|/|a_ref|: 1.868e+01/3.556e+02 4.662e+02/2.552e+02 3.063e+02/2.598e+02 1.802e+02/2.302e+02 1.803e+02/1.380e+02 1.006e+02/9.196e+01 4.458e+01/3.063e-295 0.000e+00/0.000e+00`
  - hst row +50: L_top 4.691115e+37, KE_int 1.278038e+42, KE_lat (KE_int - KEr_int) 7.582175e+41
- FREFDYN +250 (cycle 29900): `CLEAN FREFDYN cycle 29900 w 1.691e-298 |r|/|a_ref|: 1.159e+01/3.556e+02 3.983e+02/2.552e+02 2.693e+02/2.598e+02 1.479e+02/2.302e+02 1.677e+02/1.380e+02 1.160e+02/9.196e+01 3.859e+01/1.452e-294 0.000e+00/0.000e+00`
  - hst row +250: L_top 4.722485e+37, KE_int 1.269932e+42, KE_lat (KE_int - KEr_int) 7.537532e+41
- FREFDYN +500 (cycle 30150): `CLEAN FREFDYN cycle 30150 w 1.612e-298 |r|/|a_ref|: 1.011e+01/3.556e+02 4.143e+02/2.552e+02 2.787e+02/2.598e+02 2.790e+02/2.302e+02 1.899e+02/1.380e+02 1.284e+02/9.196e+01 4.176e+01/2.635e-294 0.000e+00/0.000e+00`
  - hst row +500: L_top 4.774450e+37, KE_int 1.272935e+42, KE_lat (KE_int - KEr_int) 7.631315e+41
- one-shot: `none`
- P_ledger max |END|/gross: 1.665e-15 (500 lines)
- stardrive energy residual (dE_tot - booked, from the first row) / E_tot: last 8.587e-16, max |.| 3.769e-15 (500 rows)

### S
- `start S hpc-sm-02-03 ranks 2 GPUs 2,3 BIN athena_areftau_d9ced0180 md5 b241c08a31040958e8d9a6be7cfe04d6`
- end: rc=0 end: Terminating on cycle limit wall=622 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0; CLEAN WARNING minus restart-key lines: 0
- dt: first 163.63, last 160.6, min 159.57, max 169.18 (500 rows)
- FREFDYN +50 (cycle 29700): `CLEAN FREFDYN cycle 29700 w 1.000e+00 |r|/|a_ref|: 1.787e+01/3.564e+02 4.448e+02/2.739e+02 3.072e+02/2.554e+02 1.365e+02/1.867e+02 1.885e+02/1.361e+02 8.278e+01/8.279e+01 1.783e+01/2.763e+01 0.000e+00/0.000e+00`
  - hst row +50: L_top 4.691154e+37, KE_int 1.278059e+42, KE_lat (KE_int - KEr_int) 7.582392e+41
- FREFDYN +250 (cycle 29900): `CLEAN FREFDYN cycle 29900 w 1.000e+00 |r|/|a_ref|: 1.217e+01/3.564e+02 3.754e+02/2.765e+02 2.516e+02/2.558e+02 1.570e+02/1.874e+02 1.718e+02/1.368e+02 8.002e+01/8.004e+01 2.770e+01/2.770e+01 0.000e+00/0.000e+00`
  - hst row +250: L_top 4.723078e+37, KE_int 1.269930e+42, KE_lat (KE_int - KEr_int) 7.537865e+41
- FREFDYN +500 (cycle 30150): `CLEAN FREFDYN cycle 30150 w 1.000e+00 |r|/|a_ref|: 1.054e+01/3.564e+02 3.912e+02/2.776e+02 2.977e+02/2.562e+02 3.050e+02/1.873e+02 1.823e+02/1.377e+02 7.047e+01/7.210e+01 2.798e+01/2.799e+01 0.000e+00/0.000e+00`
  - hst row +500: L_top 4.774315e+37, KE_int 1.272655e+42, KE_lat (KE_int - KEr_int) 7.630932e+41
- one-shot: `none`
- P_ledger max |END|/gross: 1.547e-15 (500 lines)
- stardrive energy residual (dE_tot - booked, from the first row) / E_tot: last 3.172e-15, max |.| 3.172e-15 (500 rows)

## Summary
- Both arms are stable over 500 cycles: rc 0, 0 CLEAN WARNING, 0 DT_RETRY, dt 159.6-169.2 s in both.
- S vs F at +500:
  - L_top 4.77432e37 vs 4.77445e37 (-2.8e-5);
  - KE_int 1.27266e42 vs 1.27294e42 (-2.2e-4);
  - KE_lat 7.6309e41 vs 7.6313e41 (-5e-5).
- Ledgers: P_ledger max |END|/gross is 1.5e-15 (S) and 1.7e-15 (F). The stardrive residual is <= 3.8e-15 in both.
- FREFDYN: S has w = 1 with a_ref nonzero in the outer bands. F shows w ~ 1.6e-298 (the tau = 1e300 reference).

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma); holders kept (USER)
