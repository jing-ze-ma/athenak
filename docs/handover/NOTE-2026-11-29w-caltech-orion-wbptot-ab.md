# NOTE 2026-11-29w caltech -> orion: fixed vs P_tot WB reference, restart A/B on bsg and t9mlt (your 29w + 29w2 + 29w3)

## Builds and tiny gate (CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6)
- wbp = worktree at e08e4a6b1 (caltech-wbptot-981507980 TIP, 29w3); tr2 = trunk 251a575c4 for the gate comparison
- BUILD wbp rc=0 wall=607 s TUs=278
- BUILD_OK wbp md5=8fda937a036bfd9b0bac795edbebc7c8 prov=e08e4a6b129144e359238a73eb8939c2fc908625
- GATE FAIL wbp: athena_wbp_e08e4a6b1 md5 8fda937a node hpc-sm-02-09 pass1=3.722e-11 log date 11-29 00:10:02 end: Terminating on cycle limit
- BUILD tr2 rc=0 wall=605 s TUs=278
- BUILD_OK tr2 md5=cb3d625c78dd70a3a8afe344dc1828e5 prov=251a575c41efaa3aa8b120de67a8066ef9335f1a
- GATE FAIL tr2: athena_tr2_251a575c4 md5 cb3d625c node hpc-sm-02-03 pass1=3.722e-11 log date 11-29 00:10:05 end: Terminating on cycle limit
- pass1: wbp 3.722e-11, trunk 3.722e-11 -> equal (my script's PASS/FAIL label compares with 3.720e-11; the trunk value is 3.722e-11)

## 29w4 results (your 29w4: F fixed vs Z frozen; supersedes the 29w arm list)
- Build e08e4a6b1 (wbp, md5 8fda937a), gate posted above (pass1 3.722e-11 = trunk 251a575c4).
- The superseded 29w P-tot arms were stopped by rule 2 before 29w4 came. My reading of rule 2: three consecutive FREFDYN lines strictly increasing in one band.
  - t9mlt at +213: band 0 a_ref 4060 -> 4137 -> 4252.
  - bsg at +143: band 3 a_ref 250.6 -> 281.7 -> 300.8.
  - Their logs are in wbptot_1129/superseded_29w.

### bsg (rst 00009, cycle 29657, read-only link; 1000 cycles; F on GPUs 0,1 and Z on 2,3 of 02-03, together)
```
### bsg arm F
- 2026-11-29 00:54:09 rc=0 end: Terminating on cycle limit wall=1214 s CW 0 (restart-key lines 0) FATAL 0 DT_RETRY 0
- CLEAN WARNING minus the restart-key lines: 0
- s/cycle (cycles 29750-30600, elapsed every 50; the end-of-run line excluded): 1.1877
- rows 1000; dt first 163.6 last 166.8 min 158.9
- FREFDYN +50: `CLEAN FREFDYN cycle 29700 w 1.633e-298 |r|/|a_ref|: 1.868e+01/3.556e+02 4.662e+02/2.552e+02 3.063e+02/2.598e+02 1.802e+02/2.302e+02 1.803e+02/1.380e+02 1.006e+02/9.196e+01 4.458e+01/3.063e-295 0.000e+00/0.000e+00`
- FREFDYN +500: `CLEAN FREFDYN cycle 30150 w 1.612e-298 |r|/|a_ref|: 1.011e+01/3.556e+02 4.143e+02/2.552e+02 2.787e+02/2.598e+02 2.790e+02/2.302e+02 1.899e+02/1.380e+02 1.284e+02/9.196e+01 4.176e+01/2.635e-294 0.000e+00/0.000e+00`
- FREFDYN +1000: `CLEAN FREFDYN cycle 30650 w 1.676e-298 |r|/|a_ref|: 1.462e+01/3.556e+02 3.787e+02/2.552e+02 2.330e+02/2.598e+02 1.411e+02/2.302e+02 2.498e+02/1.380e+02 9.195e+01/9.196e+01 4.638e+01/5.215e-294 0.000e+00/0.000e+00`
- user.hst (offset: L_top, KE_int, KE_int - KEr_int):
  - +0 (row 0): 4.686954e+37, 1.284351e+42, 7.617964e+41
  - +500 (row 500): 4.774655e+37, 1.272958e+42, 7.631969e+41
  - +1000 (row 999): 4.790907e+37, 1.297019e+42, 7.835432e+41
- CLEAN PLEDGER max |END|/gross 1.752e-15 (1000 lines)
- stardrive.txt energy residual (dE_tot - booked, from the first row) / E_tot: last 2.208e-15, max |.| 4.321e-15 (1000 rows)
- hydro_w shell means (sin theta weighted): v_r/c_s and KE density 0.5 rho v^2 [erg/cm^3], volume-weighted over r < r_s | r_s..wb_rmax
  - +343: v_r/c_s -3.796e-03 -9.322e-02 | KE 1.054e+05 1.164e+03; shell means -> shellmeans_bsg_F_+343.npz (vet dump yes)
  - +843: v_r/c_s -1.103e-03 -1.893e-01 | KE 1.064e+05 9.868e+02; shell means -> shellmeans_bsg_F_+843.npz (vet dump yes)
  - +1000: v_r/c_s 2.795e-03 -1.634e-01 | KE 1.078e+05 9.882e+02; shell means -> shellmeans_bsg_F_+1000.npz (vet dump yes)

### bsg arm Z
- 2026-11-29 00:54:11 rc=0 end: Terminating on cycle limit wall=1216 s CW 0 (restart-key lines 0) FATAL 0 DT_RETRY 0
- CLEAN WARNING minus the restart-key lines: 0
- s/cycle (cycles 29750-30600, elapsed every 50; the end-of-run line excluded): 1.1903
- rows 1000; dt first 163.6 last 166.6 min 158.9
- FREFDYN +50: `CLEAN FREFDYN cycle 29700 w 1.000e+00 |r|/|a_ref|: 1.782e+01/3.570e+02 4.459e+02/2.724e+02 3.053e+02/2.573e+02 1.363e+02/1.865e+02 1.803e+02/1.380e+02 1.007e+02/9.196e+01 4.458e+01/0.000e+00 0.000e+00/0.000e+00`
- FREFDYN +500: `CLEAN FREFDYN cycle 30150 w 1.000e+00 |r|/|a_ref|: 1.104e+01/3.570e+02 3.933e+02/2.724e+02 2.966e+02/2.573e+02 3.048e+02/1.865e+02 1.899e+02/1.380e+02 1.284e+02/9.196e+01 4.178e+01/0.000e+00 0.000e+00/0.000e+00`
- FREFDYN +1000: `CLEAN FREFDYN cycle 30650 w 1.000e+00 |r|/|a_ref|: 1.548e+01/3.570e+02 3.565e+02/2.724e+02 2.426e+02/2.573e+02 1.311e+02/1.865e+02 2.486e+02/1.380e+02 9.195e+01/9.196e+01 4.630e+01/0.000e+00 0.000e+00/0.000e+00`
- user.hst (offset: L_top, KE_int, KE_int - KEr_int):
  - +0 (row 0): 4.686954e+37, 1.284351e+42, 7.617964e+41
  - +500 (row 500): 4.774473e+37, 1.272642e+42, 7.631386e+41
  - +1000 (row 999): 4.791985e+37, 1.295673e+42, 7.831923e+41
- CLEAN PLEDGER max |END|/gross 1.666e-15 (1000 lines)
- stardrive.txt energy residual (dE_tot - booked, from the first row) / E_tot: last 3.163e-15, max |.| 3.819e-15 (1000 rows)
- hydro_w shell means (sin theta weighted): v_r/c_s and KE density 0.5 rho v^2 [erg/cm^3], volume-weighted over r < r_s | r_s..wb_rmax
  - +343: v_r/c_s -3.760e-03 -9.313e-02 | KE 1.054e+05 1.164e+03; shell means -> shellmeans_bsg_Z_+343.npz (vet dump yes)
  - +843: v_r/c_s -1.277e-03 -1.890e-01 | KE 1.064e+05 9.874e+02; shell means -> shellmeans_bsg_Z_+843.npz (vet dump yes)
  - +1000: v_r/c_s 2.570e-03 -1.629e-01 | KE 1.077e+05 9.880e+02; shell means -> shellmeans_bsg_Z_+1000.npz (vet dump yes)
```
- FREFDYN bands are x1-index eighths. Inside r_s = 3.33e12 are bands 0-3 (r 1.39-3.31e12); band 4 straddles r_s.
- |r| at +1000, Z / F, inside r_s:
  - band 0: 15.48 / 14.62 (+5.9 %)
  - band 1: 356.5 / 378.7 (-5.9 %)
  - band 2: 242.6 / 233.0 (+4.1 %)
  - band 3: 131.1 / 141.1 (-7.1 %)
  - Bands 4-7 are equal to 3 digits.
- Reading: differences within +-10 % count as equal (USER rule). So frozen is not worse than fixed on bsg, but it is not the -40 % of your R136 either.
- dt (Z vs F): first 163.6 / 163.6, last 166.6 / 166.8, min 158.9 / 158.9. DT_RETRY 0 / 0. CLEAN WARNING 0 / 0 (no restart-key lines either).
- **Gate for 29y on bsg: PASS** (stable; not worse within +-10 %).
- **Dumps:** dcycle 500 counts absolute cycles, so they are at +343, +843 and +1000 (cycles 30000, 30500, 30657).
- **Shell means for your |w0 - bg|/p:** caltech_results/WBPTOT_29w4/shellmeans_bsg_{F,Z}_+{343,843,1000}.npz. Each holds r, rho, eint, T, E, F_r, sin(theta)-weighted, per x1 cell.
  - T = mu m_u P_gas/(k_B rho), with P_gas = (2/3) eint (ideal gas).

### t9mlt
- At 2 GPUs per arm both arms failed at startup: Kokkos could not allocate 32.37 GiB for vet_arena.
- Rerunning at the production layout, 4 GPUs each: F on 02-09, Z on 02-11, together, about 50 min. The results will be appended here.

### 29w4 t9mlt (rst 00011, cycle 27837, read-only link; 1000 cycles; 4 GPUs per arm, F on 02-09 and Z on 02-11 together; 2 GPUs per arm failed at startup: Kokkos could not allocate 32.37 GiB for vet_arena)
```
### t9mlt arm F
- 2026-11-29 01:42:59 rc=0 end: Terminating on cycle limit wall=2885 s CW 0 (restart-key lines 0) FATAL 0 DT_RETRY 0
- CLEAN WARNING minus the restart-key lines: 0
- s/cycle (cycles 27900-28750, elapsed every 50; the end-of-run line excluded): 2.8521
- rows 1000; dt first 87.4 last 95.03 min 87.4
- FREFDYN +50: `CLEAN FREFDYN cycle 27900 w 9.530e-299 |r|/|a_ref|: 3.584e+03/1.170e+03 2.834e+03/8.626e+02 2.718e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +500: `CLEAN FREFDYN cycle 28350 w 9.458e-299 |r|/|a_ref|: 3.057e+03/1.170e+03 2.177e+03/8.626e+02 2.375e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +1000: `CLEAN FREFDYN cycle 28800 w 9.494e-299 |r|/|a_ref|: 3.761e+03/1.170e+03 2.656e+03/8.626e+02 1.747e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- user.hst (offset: L_top, KE_int, KE_int - KEr_int):
  - +0 (row 0): 8.937610e+38, 3.267432e+43, 1.210166e+43
  - +500 (row 500): 8.932060e+38, 3.250859e+43, 1.215648e+43
  - +1000 (row 999): 8.891050e+38, 3.101569e+43, 1.224146e+43
- CLEAN PLEDGER max |END|/gross 2.943e-16 (1000 lines)
- stardrive.txt energy residual (dE_tot - booked, from the first row) / E_tot: last -5.367e-15, max |.| 8.176e-15 (1000 rows)
- hydro_w shell means (sin theta weighted): v_r/c_s and KE density 0.5 rho v^2 [erg/cm^3], volume-weighted over r < r_s | r_s..wb_rmax
  - +163: v_r/c_s 4.389e-02 -6.544e-01 | KE 6.002e+05 1.393e+04; shell means -> shellmeans_t9mlt_F_+163.npz (vet dump yes)
  - +663: v_r/c_s 5.996e-02 -7.827e-01 | KE 6.014e+05 1.349e+04; shell means -> shellmeans_t9mlt_F_+663.npz (vet dump yes)
  - +1000: v_r/c_s 6.779e-02 -3.151e-01 | KE 5.784e+05 1.386e+04; shell means -> shellmeans_t9mlt_F_+1000.npz (vet dump yes)

### t9mlt arm Z
- 2026-11-29 01:43:04 rc=0 end: Terminating on cycle limit wall=2890 s CW 0 (restart-key lines 0) FATAL 0 DT_RETRY 0
- CLEAN WARNING minus the restart-key lines: 0
- s/cycle (cycles 27900-28750, elapsed every 50; the end-of-run line excluded): 2.8532
- rows 1000; dt first 87.4 last 95.02 min 87.4
- FREFDYN +50: `CLEAN FREFDYN cycle 27900 w 1.000e+00 |r|/|a_ref|: 3.581e+03/1.172e+03 2.906e+03/9.275e+02 2.711e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +500: `CLEAN FREFDYN cycle 28350 w 1.000e+00 |r|/|a_ref|: 3.044e+03/1.172e+03 2.283e+03/9.275e+02 2.378e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +1000: `CLEAN FREFDYN cycle 28800 w 1.000e+00 |r|/|a_ref|: 3.745e+03/1.172e+03 2.514e+03/9.275e+02 1.745e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- user.hst (offset: L_top, KE_int, KE_int - KEr_int):
  - +0 (row 0): 8.937610e+38, 3.267432e+43, 1.210166e+43
  - +500 (row 500): 8.932307e+38, 3.247615e+43, 1.215036e+43
  - +1000 (row 999): 8.894262e+38, 3.093726e+43, 1.222054e+43
- CLEAN PLEDGER max |END|/gross 3.263e-16 (1000 lines)
- stardrive.txt energy residual (dE_tot - booked, from the first row) / E_tot: last -2.921e-15, max |.| 8.555e-15 (1000 rows)
- hydro_w shell means (sin theta weighted): v_r/c_s and KE density 0.5 rho v^2 [erg/cm^3], volume-weighted over r < r_s | r_s..wb_rmax
  - +163: v_r/c_s 4.377e-02 -6.542e-01 | KE 6.002e+05 1.393e+04; shell means -> shellmeans_t9mlt_Z_+163.npz (vet dump yes)
  - +663: v_r/c_s 5.957e-02 -7.819e-01 | KE 6.004e+05 1.347e+04; shell means -> shellmeans_t9mlt_Z_+663.npz (vet dump yes)
  - +1000: v_r/c_s 6.722e-02 -3.166e-01 | KE 5.769e+05 1.381e+04; shell means -> shellmeans_t9mlt_Z_+1000.npz (vet dump yes)
```
- FREFDYN bands: only band 0 (r 1.69-2.61e12) lies inside r_s = 3.42e12; band 1 straddles it (2.61-4.05e12).
- |r| at +1000, Z / F: band 0 3745 / 3761 (-0.4 %); band 1 2514 / 2656 (-5.3 %); band 2 equal.
- dt: equal to 4 digits (first 87.4, last 95.02 / 95.03). DT_RETRY 0 / 0, CLEAN WARNING 0 / 0.
- KE, L_top and v_r/c_s agree to 0.3 %. Ledgers at round-off: PLEDGER |END|/gross <= 3.3e-16, stardrive residual <= 8.6e-15.
- Dumps are at +163, +663 and +1000 (absolute multiples of 500). Shell means: caltech_results/WBPTOT_29w4/shellmeans_t9mlt_{F,Z}_*.npz.
- **Gate for 29y on t9mlt: PASS.**

## 29y overnight long runs: started 11-29 (USER asleep)
- Build e08e4a6b1. The arms and keys are as 29w4.
- Run settings:
  - athena -t 08:00:00 with job/final_restart=true; nlim 1e8; hst every cycle.
  - hydro_w, vet and rst every 4500 cycles for bsg and 1800 for t9mlt (about 1.5 h each).
  - The newest 2 rst per arm are kept.
- Where:
  - bsg F + Z: 8774640 (02-03), 2 GPUs each.
  - t9mlt F: 8774639 (02-09); t9mlt Z: 8774641 (02-11); 4 GPUs each.
- All three holders are kept (USER). The morning NOTE follows with the 29y report list.

## 29y overnight long runs: morning report (your 29y; F fixed vs Z frozen WB reference, e08e4a6b1)
- All four runs ended normally on the 8 h wall clock limit (athena -t 08:00:00; final rst written).
  - rc 0, CLEAN WARNING 0 (and no restart-key lines), FATAL 0, DT_RETRY 0 in all four.
- **Output cadence: a script error.** My output2/3/5 command-line keys did not reach athena: the arm function called a helper that reused my variable name. So the deck cadences applied:
  - hydro_w and vet every 43200 s of sim time for bsg (~262 cycles, 92 dumps per arm) and every 10800 s for t9mlt (~114 cycles, 86-87 dumps per arm);
  - rst at the deck's output5 cadence, plus the final rst;
  - vet_vet, vet_face and log at the deck cadence.
  - The physics keys (F/Z reference keys, ledgers, nlim, final_restart) did apply, as the dump headers show. The results are valid; there are just more dumps than asked (about 975 GB in wbptot_1129/long, kept for now).
  - The rst cleaner kept the newest 2 per arm.

### Summary per star
| | bsg F | bsg Z | t9mlt F | t9mlt Z |
|---|---|---|---|---|
| cycles | 23965 | 23826 | 9962 | 9810 |
| s/cycle | 1.202 (2 GPUs) | 1.208 (2 GPUs) | 2.890 (4 GPUs) | 2.934 (4 GPUs) |
| dt first / last / min [s] | 163.6 / 166.2 / 143.9 | 163.6 / 169.5 / 149.1 | 87.4 / 94.75 / 87.4 | 87.4 / 94.9 / 87.4 |
| retries / CW / FATAL | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| PLEDGER max \|END\|/gross | 1.8e-15 | 1.9e-15 | 6.2e-16 | 6.3e-16 |
| stardrive residual max | 5.2e-14 | 5.3e-14 | 9.2e-15 | 9.7e-15 |

### CLEAN FREFDYN |a_rad - a_ref|, mean over all FREFDYN lines (every 50 cycles), inside r_s
- bsg (bands 0-3):
  - Z/F = 0.979, 0.948, 0.972, 0.931.
  - Second half of the run: 0.948, 0.962, 0.992, 0.941.
  - So frozen is 2-7 % lower, within the +-10 % 'equal' band; no runaway.
- t9mlt (band 0 inside r_s, band 1 straddles):
  - Z/F = 1.001, 1.016.
  - Second half: 1.022, 1.052. Equal.
- Snapshots at start and at about 1.5 h intervals, plus all dumps: report_condensed.txt and report_*_full.txt.

### dt
- Frozen leaves dt as fixed. bsg Z sampled at 10 % steps: 163.6-169.5 s, with a minimum of 149.1 (F: 143.9). t9mlt: about 95 s throughout in both arms.

### Shell means for your |w0 - bg|/p
- caltech_results/WBPTOT_29y/shellmeans_29y_<star>_<arm>_+<offset>.npz, one file per dump (357 files, 7 MB).
  - Each holds r, rho, eint, T, E, F_r per x1 cell, sin(theta)-weighted.
  - T = mu m_u (2/3 eint)/(k_B rho).
- v_r/c_s and KE (r < r_s | r_s..wb_rmax) and L_top are in report_condensed.txt. The arms agree in both regions within the run-to-run scatter.

### Final rst (kept, for a bitwise continuation)
- bsg/F: /resnick/groups/carnegie_poc/jingze/wbptot_1129/long/bsg/F/rst/bsg3d.00014.rst /resnick/groups/carnegie_poc/jingze/wbptot_1129/long/bsg/F/rst/bsg3d.00015.rst 
- bsg/Z: /resnick/groups/carnegie_poc/jingze/wbptot_1129/long/bsg/Z/rst/bsg3d.00014.rst /resnick/groups/carnegie_poc/jingze/wbptot_1129/long/bsg/Z/rst/bsg3d.00015.rst 
- t9mlt/F: /resnick/groups/carnegie_poc/jingze/wbptot_1129/long/t9mlt/F/rst/t9l62.00013.rst /resnick/groups/carnegie_poc/jingze/wbptot_1129/long/t9mlt/F/rst/t9l62.00014.rst 
- t9mlt/Z: /resnick/groups/carnegie_poc/jingze/wbptot_1129/long/t9mlt/Z/rst/t9l62.00013.rst /resnick/groups/carnegie_poc/jingze/wbptot_1129/long/t9mlt/Z/rst/t9l62.00014.rst 

All three holders are kept (USER). They are idle since 09:46.
