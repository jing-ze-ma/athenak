# NOTE 2026-11-29af caltech -> orion: automatic r_s for wb_eos_total, bsg and t9mlt relaxed restarts (your 29af)

## Build and tiny gate (worktree wt_orion1121/wb3 at 095761bf7; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD wb3 rc=0 wall=689 s TUs=278
- BUILD_OK wb3 md5=ad853dbde18401d2e440bacf0d7bb019 prov=095761bf75a4ce06a4bfab458d6e6586273d38da
- GATE PASS wb3: athena_wb3_095761bf7 md5 ad853dbd node hpc-sm-02-11 pass1=3.722e-11 log date 11-29 14:30:22 end: Terminating on cycle limit

## Results (all arms done; t9mlt F step 2 ended on its wall cap at 19:06; holders not released, USER keeps them)

**Steps run**
- Step 1, 300 cycles on all 6 arms. bsg A was stopped by rule 1 at row 242 (dt_T 100.5 < 0.7 x dt_F 169.1). Its dt had been falling since row ~80: 163.6 -> 109.7 -> 135 -> 100.5, min 93.4. KE_int grew +10.6 % (F: -1.1 %) and L_top fell -3.0 %. So bsg has no step 2.
- Step 2 ran on t9mlt only, from the same restart, with dumps and rst every ~1 h:
  - F: 3698 cycles, ended on its 3 h wall cap.
  - H and A: stopped by rule 3a at cycle 28150 (+313). Band 0 went H 4064 -> 4117 -> 4435 and A 4051 -> 4070 -> 4391, against F's 3905.
- **Caveat on the 3a stops.** Band 0's |r| is larger in H and A than in F from the very first FREFDYN line (27850: 4071 vs 3258; +50: 4333 vs 3584). F's own band 0 swings 2846-3905 over step 2. So "ends above F" is always true for H/A in band 0, and the stop came from three rising lines of a quantity that moves by +-10 % between lines in every arm. No other signal in H/A was bad: dt equal to F to 0.2 %, 0 DT_RETRY, 0 CW, ledgers at round-off.
- KE_int over the first 300 cycles: F -1.5 %, H +0.2 %, A -0.2 %.

**Arm A's automatic r_s**
- **t9mlt: FAIL.** Every line has r_s = 2.827512e12, the convective onset, which is 5.9e11 below the hand value 3.42e12 (width 1.2e11).
  - The ray cut is 0 at setup, then 3.276e12 -> 3.254e12 -> 3.232e12 -> 3.209e12, drifting inward about 2.2e10 per change. That is also below the hand value by 1.4-2.1e11, outside the width.
  - The rule min(cut, onset) picks the onset.
- **bsg: PASS.** r_s 3.326316e12, then 3.315445e12, both equal to the ray cut. There is no convective onset (1e300). The offsets from the hand value 3.33e12 are -3.7e9 and -1.5e10, inside the width 6e10.

**One-shot `wb_eos_total |w0 - bg|/p` line (inside r_s, rank 0)**

| arm | mean | max |
|---|---|---|
| t9mlt H | 4.345e-2 | 3.60 |
| t9mlt A | 1.281e-2 | 2.48 |
| bsg H | 7.05e-3 | 0.426 |
| bsg A | 1.34e-2 | **900** |

**All arms**
- 0 CW (after removing the restart-key notes), 0 FATAL, 0 DT_RETRY.
- P_ledger max |END|/gross <= 1.9e-15, and the stardrive energy residual <= 8.8e-15 of E_tot, in every arm.

**Shell means (sin theta weighted, volume-weighted over r < r_s | r_s..wb_rmax)**

v_r/c_s (in each cell: r < r_s / r_s..wb_rmax):

| dump | F | H | A |
|---|---|---|---|
| t9mlt +300 | 4.42e-2 / -0.726 | 4.06e-2 / -0.728 | 4.39e-2 / -0.730 |
| bsg +300 | -3.48e-3 / -0.0954 | -3.85e-3 / -0.0954 | — (stopped at +242) |

KE density in erg/cm^3 (same split):

| dump | F | H | A |
|---|---|---|---|
| t9mlt +300 | 6.01e5 / 1.37e4 | 6.12e5 / 1.37e4 | 6.09e5 / 1.37e4 |
| bsg +300 | 1.053e5 / 1.184e3 | 1.054e5 / 1.183e3 | — |

t9mlt F through step 2: v_r/c_s inside r_s stays at 0.04-0.07, and the KE density inside r_s falls from 5.80e5 to 5.00e5 between +963 and +3698. The shell-mean npz files are in wbauto_1129 on Caltech (shellmeans_<step>_<star>_<arm>_<offset>.npz).

**Speed (s/cycle)**
- t9mlt: F 2.901, H 2.916, A 2.901.
- bsg: F 1.139, H 1.135, A 1.171.

**Rst kept:** t9mlt F step 2 kept its newest 2 rst (t9l62.00014/00015). H and A had none yet when they were stopped.

The full per-arm output of waf.py follows: FREFDYN per band at first / +50 / +300 / each dump / last, user.hst L_top, KE_int and KE_lat at 7 points, ledgers, residuals and shell means.

<details><summary>waf.py output</summary>

```

### s1 t9mlt arm F
- 2026-11-29 15:57:00 rc=0 end: Terminating on cycle limit wall=897 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
- CLEAN WARNING minus the restart-key lines: 0
- s/cycle (cycles 27900-28050, elapsed every 50; the end-of-run line excluded): 2.9009
- rows 300; dt first 87.4 last 95.14 min 87.4; dt at 10 % steps: 87.4 95.32 95.3 95.3 95.29 95.27 95.26 95.26 95.25 95.21 95.14
- FREFDYN first: `CLEAN FREFDYN cycle 27850 w 9.533e-299 |r|/|a_ref|: 3.258e+03/1.170e+03 2.812e+03/8.626e+02 2.538e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +50: `CLEAN FREFDYN cycle 27900 w 9.530e-299 |r|/|a_ref|: 3.584e+03/1.170e+03 2.834e+03/8.626e+02 2.718e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +300: `CLEAN FREFDYN cycle 28100 w 9.523e-299 |r|/|a_ref|: 3.253e+03/1.170e+03 2.435e+03/8.626e+02 1.968e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- one-shot: `none (arm F)`
- FREFDYN at dump cycle 28000 (+163): `CLEAN FREFDYN cycle 28000 w 9.526e-299 |r|/|a_ref|: 3.354e+03/1.170e+03 2.242e+03/8.626e+02 1.929e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN at dump cycle 28137 (+300): `CLEAN FREFDYN cycle 28100 w 9.523e-299 |r|/|a_ref|: 3.253e+03/1.170e+03 2.435e+03/8.626e+02 1.968e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN last: `CLEAN FREFDYN cycle 28100 w 9.523e-299 |r|/|a_ref|: 3.253e+03/1.170e+03 2.435e+03/8.626e+02 1.968e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- final rst: 
- user.hst (offset: L_top, KE_int, KE_int - KEr_int):
  - +0: 8.937610e+38, 3.267432e+43, 1.210166e+43
  - +50: 8.899249e+38, 3.246470e+43, 1.210040e+43
  - +100: 8.870235e+38, 3.229286e+43, 1.208812e+43
  - +150: 8.863014e+38, 3.217381e+43, 1.207046e+43
  - +200: 8.868764e+38, 3.211883e+43, 1.205847e+43
  - +250: 8.879117e+38, 3.212908e+43, 1.205625e+43
  - +299: 8.875901e+38, 3.219467e+43, 1.206218e+43
- CLEAN PLEDGER max |END|/gross 2.943e-16 (300 lines)
- stardrive.txt energy residual (dE_tot - booked, from the first row) / E_tot: last -5.659e-15, max |.| 7.798e-15 (300 rows)
- hydro_w shell means (sin theta weighted): v_r/c_s and KE density 0.5 rho v^2 [erg/cm^3], volume-weighted over r < r_s | r_s..wb_rmax
  - +163: v_r/c_s 4.389e-02 -6.544e-01 | KE 6.002e+05 1.393e+04; shell means -> shellmeans_s1_t9mlt_F_+163.npz (vet dump yes)
  - +300: v_r/c_s 4.423e-02 -7.257e-01 | KE 6.014e+05 1.369e+04; shell means -> shellmeans_s1_t9mlt_F_+300.npz (vet dump yes)

### s1 t9mlt arm H
- 2026-11-29 15:57:01 rc=0 end: Terminating on cycle limit wall=898 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
- CLEAN WARNING minus the restart-key lines: 0
- s/cycle (cycles 27900-28050, elapsed every 50; the end-of-run line excluded): 2.9164
- rows 300; dt first 87.4 last 94.92 min 87.4; dt at 10 % steps: 87.4 95.3 95.29 95.27 95.24 95.21 95.21 95.19 95.11 95.01 94.92
- FREFDYN first: `CLEAN FREFDYN cycle 27850 w 1.000e+00 |r|/|a_ref|: 4.071e+03/3.879e+03 3.524e+03/3.021e+03 2.537e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +50: `CLEAN FREFDYN cycle 27900 w 1.000e+00 |r|/|a_ref|: 4.333e+03/4.029e+03 3.506e+03/3.063e+03 2.691e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +300: `CLEAN FREFDYN cycle 28100 w 1.000e+00 |r|/|a_ref|: 4.117e+03/4.328e+03 3.158e+03/3.014e+03 1.904e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- one-shot: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 4.345e-02 max 3.604e+00 over 6422528`
- FREFDYN at dump cycle 28000 (+163): `CLEAN FREFDYN cycle 28000 w 1.000e+00 |r|/|a_ref|: 4.099e+03/4.065e+03 2.970e+03/3.087e+03 1.908e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN at dump cycle 28137 (+300): `CLEAN FREFDYN cycle 28100 w 1.000e+00 |r|/|a_ref|: 4.117e+03/4.328e+03 3.158e+03/3.014e+03 1.904e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN last: `CLEAN FREFDYN cycle 28100 w 1.000e+00 |r|/|a_ref|: 4.117e+03/4.328e+03 3.158e+03/3.014e+03 1.904e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- final rst: 
- user.hst (offset: L_top, KE_int, KE_int - KEr_int):
  - +0: 8.937610e+38, 3.267548e+43, 1.210167e+43
  - +50: 8.895590e+38, 3.254409e+43, 1.210980e+43
  - +100: 8.861994e+38, 3.246786e+43, 1.211019e+43
  - +150: 8.850322e+38, 3.245036e+43, 1.210788e+43
  - +200: 8.852920e+38, 3.249248e+43, 1.211310e+43
  - +250: 8.861407e+38, 3.258969e+43, 1.212819e+43
  - +299: 8.857453e+38, 3.272931e+43, 1.215124e+43
- CLEAN PLEDGER max |END|/gross 3.456e-16 (300 lines)
- stardrive.txt energy residual (dE_tot - booked, from the first row) / E_tot: last -2.504e-15, max |.| 6.366e-15 (300 rows)
- hydro_w shell means (sin theta weighted): v_r/c_s and KE density 0.5 rho v^2 [erg/cm^3], volume-weighted over r < r_s | r_s..wb_rmax
  - +163: v_r/c_s 4.132e-02 -6.551e-01 | KE 6.061e+05 1.392e+04; shell means -> shellmeans_s1_t9mlt_H_+163.npz (vet dump yes)
  - +300: v_r/c_s 4.057e-02 -7.275e-01 | KE 6.117e+05 1.366e+04; shell means -> shellmeans_s1_t9mlt_H_+300.npz (vet dump yes)

### s1 t9mlt arm A
- 2026-11-29 15:56:55 rc=0 end: Terminating on cycle limit wall=892 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
- CLEAN WARNING minus the restart-key lines: 0
- s/cycle (cycles 27900-28050, elapsed every 50; the end-of-run line excluded): 2.9011
- rows 300; dt first 87.4 last 94.83 min 87.4; dt at 10 % steps: 87.4 95.29 95.25 95.22 95.18 95.15 95.13 95.11 95.03 94.93 94.83
- FREFDYN first: `CLEAN FREFDYN cycle 27850 w 1.000e+00 |r|/|a_ref|: 4.071e+03/3.879e+03 3.074e+03/3.022e+03 2.540e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +50: `CLEAN FREFDYN cycle 27900 w 1.000e+00 |r|/|a_ref|: 4.333e+03/4.029e+03 3.359e+03/3.062e+03 2.722e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +300: `CLEAN FREFDYN cycle 28100 w 1.000e+00 |r|/|a_ref|: 4.070e+03/4.317e+03 3.144e+03/3.032e+03 1.924e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- A r_s line: `star_vet: wb_eos_total r_s 2.827512e+12 (ray cut 0.000000e+00, convective onset 2.827512e+12)` -> r_s - hand -5.925e+11 (hand 3.420e+12, width 1.2e+11: FAIL); cut 0.0000e+00, onset 2.8275e+12
- A r_s line: `star_vet: wb_eos_total r_s 2.827512e+12 (ray cut 3.276131e+12, convective onset 2.827512e+12)` -> r_s - hand -5.925e+11 (hand 3.420e+12, width 1.2e+11: FAIL); cut 3.2761e+12, onset 2.8275e+12
- A r_s line: `star_vet: wb_eos_total r_s 2.827512e+12 (ray cut 3.253753e+12, convective onset 2.827512e+12)` -> r_s - hand -5.925e+11 (hand 3.420e+12, width 1.2e+11: FAIL); cut 3.2538e+12, onset 2.8275e+12
- A r_s line: `star_vet: wb_eos_total r_s 2.827512e+12 (ray cut 3.231528e+12, convective onset 2.827512e+12)` -> r_s - hand -5.925e+11 (hand 3.420e+12, width 1.2e+11: FAIL); cut 3.2315e+12, onset 2.8275e+12
- one-shot: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 1.281e-02 max 2.477e+00 over 4521984`
- FREFDYN at dump cycle 28000 (+163): `CLEAN FREFDYN cycle 28000 w 1.000e+00 |r|/|a_ref|: 4.096e+03/4.062e+03 2.940e+03/3.028e+03 1.943e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN at dump cycle 28137 (+300): `CLEAN FREFDYN cycle 28100 w 1.000e+00 |r|/|a_ref|: 4.070e+03/4.317e+03 3.144e+03/3.032e+03 1.924e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN last: `CLEAN FREFDYN cycle 28100 w 1.000e+00 |r|/|a_ref|: 4.070e+03/4.317e+03 3.144e+03/3.032e+03 1.924e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- final rst: 
- user.hst (offset: L_top, KE_int, KE_int - KEr_int):
  - +0: 8.937610e+38, 3.267519e+43, 1.210166e+43
  - +50: 8.898916e+38, 3.252233e+43, 1.210723e+43
  - +100: 8.870533e+38, 3.242454e+43, 1.210425e+43
  - +150: 8.863307e+38, 3.238607e+43, 1.209762e+43
  - +200: 8.869070e+38, 3.240737e+43, 1.209753e+43
  - +250: 8.878763e+38, 3.248399e+43, 1.210695e+43
  - +299: 8.873851e+38, 3.260366e+43, 1.212418e+43
- CLEAN PLEDGER max |END|/gross 2.708e-16 (300 lines)
- stardrive.txt energy residual (dE_tot - booked, from the first row) / E_tot: last -2.725e-15, max |.| 4.525e-15 (300 rows)
- hydro_w shell means (sin theta weighted): v_r/c_s and KE density 0.5 rho v^2 [erg/cm^3], volume-weighted over r < r_s | r_s..wb_rmax
  - +163: v_r/c_s 4.386e-02 -6.562e-01 | KE 6.047e+05 1.394e+04; shell means -> shellmeans_s1_t9mlt_A_+163.npz (vet dump yes)
  - +300: v_r/c_s 4.389e-02 -7.301e-01 | KE 6.092e+05 1.371e+04; shell means -> shellmeans_s1_t9mlt_A_+300.npz (vet dump yes)

### s1 bsg arm F
- 2026-11-29 16:03:45 rc=0 end: Terminating on cycle limit wall=373 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
- CLEAN WARNING minus the restart-key lines: 0
- s/cycle (cycles 29750-29900, elapsed every 50; the end-of-run line excluded): 1.1394
- rows 300; dt first 163.6 last 167.3 min 159.6; dt at 10 % steps: 163.6 163.6 162.2 159.9 160.5 164.1 167.6 169 169.1 169.1 167.3
- FREFDYN first: `CLEAN FREFDYN cycle 29700 w 1.633e-298 |r|/|a_ref|: 1.868e+01/3.556e+02 4.662e+02/2.552e+02 3.063e+02/2.598e+02 1.802e+02/2.302e+02 1.803e+02/1.380e+02 1.006e+02/9.196e+01 4.458e+01/3.063e-295 0.000e+00/0.000e+00`
- FREFDYN +50: `CLEAN FREFDYN cycle 29700 w 1.633e-298 |r|/|a_ref|: 1.868e+01/3.556e+02 4.662e+02/2.552e+02 3.063e+02/2.598e+02 1.802e+02/2.302e+02 1.803e+02/1.380e+02 1.006e+02/9.196e+01 4.458e+01/3.063e-295 0.000e+00/0.000e+00`
- FREFDYN +300: `CLEAN FREFDYN cycle 29950 w 1.678e-298 |r|/|a_ref|: 1.082e+01/3.556e+02 4.789e+02/2.552e+02 2.726e+02/2.598e+02 1.707e+02/2.302e+02 1.702e+02/1.380e+02 1.051e+02/9.196e+01 3.768e+01/1.706e-294 0.000e+00/0.000e+00`
- one-shot: `none (arm F)`
- FREFDYN at dump cycle 29957 (+300): `CLEAN FREFDYN cycle 29950 w 1.678e-298 |r|/|a_ref|: 1.082e+01/3.556e+02 4.789e+02/2.552e+02 2.726e+02/2.598e+02 1.707e+02/2.302e+02 1.702e+02/1.380e+02 1.051e+02/9.196e+01 3.768e+01/1.706e-294 0.000e+00/0.000e+00`
- FREFDYN last: `CLEAN FREFDYN cycle 29950 w 1.678e-298 |r|/|a_ref|: 1.082e+01/3.556e+02 4.789e+02/2.552e+02 2.726e+02/2.598e+02 1.707e+02/2.302e+02 1.702e+02/1.380e+02 1.051e+02/9.196e+01 3.768e+01/1.706e-294 0.000e+00/0.000e+00`
- final rst: 
- user.hst (offset: L_top, KE_int, KE_int - KEr_int):
  - +0: 4.686954e+37, 1.284351e+42, 7.617964e+41
  - +50: 4.691220e+37, 1.277930e+42, 7.581575e+41
  - +100: 4.697803e+37, 1.273664e+42, 7.558442e+41
  - +150: 4.705755e+37, 1.271302e+42, 7.547787e+41
  - +200: 4.714061e+37, 1.270265e+42, 7.542212e+41
  - +250: 4.722656e+37, 1.269930e+42, 7.537481e+41
  - +299: 4.732443e+37, 1.270002e+42, 7.538397e+41
- CLEAN PLEDGER max |END|/gross 1.665e-15 (300 lines)
- stardrive.txt energy residual (dE_tot - booked, from the first row) / E_tot: last 9.896e-16, max |.| 2.634e-15 (300 rows)
- hydro_w shell means (sin theta weighted): v_r/c_s and KE density 0.5 rho v^2 [erg/cm^3], volume-weighted over r < r_s | r_s..wb_rmax
  - +300: v_r/c_s -3.484e-03 -9.537e-02 | KE 1.053e+05 1.184e+03; shell means -> shellmeans_s1_bsg_F_+300.npz (vet dump yes)

### s1 bsg arm H
- 2026-11-29 16:03:40 rc=0 end: Terminating on cycle limit wall=368 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
- CLEAN WARNING minus the restart-key lines: 0
- s/cycle (cycles 29750-29900, elapsed every 50; the end-of-run line excluded): 1.1350
- rows 300; dt first 163.6 last 167.2 min 159.4; dt at 10 % steps: 163.6 163.5 162.1 159.7 160.4 164.1 167.6 169 169.1 169.1 167.2
- FREFDYN first: `CLEAN FREFDYN cycle 29700 w 1.000e+00 |r|/|a_ref|: 1.014e+00/3.586e+02 1.501e+02/7.305e+02 5.437e+01/5.708e+02 5.848e+01/2.509e+02 1.802e+02/1.570e+02 1.007e+02/9.196e+01 4.459e+01/0.000e+00 0.000e+00/0.000e+00`
- FREFDYN +50: `CLEAN FREFDYN cycle 29700 w 1.000e+00 |r|/|a_ref|: 1.014e+00/3.586e+02 1.501e+02/7.305e+02 5.437e+01/5.708e+02 5.848e+01/2.509e+02 1.802e+02/1.570e+02 1.007e+02/9.196e+01 4.459e+01/0.000e+00 0.000e+00/0.000e+00`
- FREFDYN +300: `CLEAN FREFDYN cycle 29950 w 1.000e+00 |r|/|a_ref|: 1.099e+00/3.587e+02 1.780e+02/7.752e+02 6.484e+01/5.247e+02 4.167e+01/3.409e+02 1.702e+02/1.533e+02 1.051e+02/9.196e+01 3.769e+01/0.000e+00 0.000e+00/0.000e+00`
- one-shot: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 7.046e-03 max 4.261e-01 over 8192000`
- FREFDYN at dump cycle 29957 (+300): `CLEAN FREFDYN cycle 29950 w 1.000e+00 |r|/|a_ref|: 1.099e+00/3.587e+02 1.780e+02/7.752e+02 6.484e+01/5.247e+02 4.167e+01/3.409e+02 1.702e+02/1.533e+02 1.051e+02/9.196e+01 3.769e+01/0.000e+00 0.000e+00/0.000e+00`
- FREFDYN last: `CLEAN FREFDYN cycle 29950 w 1.000e+00 |r|/|a_ref|: 1.099e+00/3.587e+02 1.780e+02/7.752e+02 6.484e+01/5.247e+02 4.167e+01/3.409e+02 1.702e+02/1.533e+02 1.051e+02/9.196e+01 3.769e+01/0.000e+00 0.000e+00/0.000e+00`
- final rst: 
- user.hst (offset: L_top, KE_int, KE_int - KEr_int):
  - +0: 4.686954e+37, 1.284351e+42, 7.617976e+41
  - +50: 4.691664e+37, 1.278096e+42, 7.582090e+41
  - +100: 4.698406e+37, 1.274007e+42, 7.559841e+41
  - +150: 4.706416e+37, 1.271781e+42, 7.549641e+41
  - +200: 4.714726e+37, 1.270801e+42, 7.544384e+41
  - +250: 4.723350e+37, 1.270418e+42, 7.539895e+41
  - +299: 4.733249e+37, 1.270333e+42, 7.541218e+41
- CLEAN PLEDGER max |END|/gross 1.898e-15 (300 lines)
- stardrive.txt energy residual (dE_tot - booked, from the first row) / E_tot: last 1.441e-15, max |.| 3.196e-15 (300 rows)
- hydro_w shell means (sin theta weighted): v_r/c_s and KE density 0.5 rho v^2 [erg/cm^3], volume-weighted over r < r_s | r_s..wb_rmax
  - +300: v_r/c_s -3.845e-03 -9.536e-02 | KE 1.054e+05 1.183e+03; shell means -> shellmeans_s1_bsg_H_+300.npz (vet dump yes)

### s1 bsg arm A
- 2026-11-29 16:02:40 rc=0 end:  wall=308 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
- CLEAN WARNING minus the restart-key lines: 0
- s/cycle (cycles 29750-29850, elapsed every 50; the end-of-run line excluded): 1.1712
- rows 243; dt first 163.6 last 100.5 min 93.38; dt at 10 % steps: 163.6 153.6 149.8 148.5 109.7 144 135.2 146.8 135 123.8 100.5
- FREFDYN first: `CLEAN FREFDYN cycle 29700 w 1.000e+00 |r|/|a_ref|: 8.273e-02/3.578e+02 1.203e+03/1.226e+03 7.491e+02/9.543e+02 1.260e+00/2.523e+02 4.272e+01/3.157e+02 1.994e+01/1.378e+02 1.242e+00/4.463e+01 0.000e+00/0.000e+00`
- FREFDYN +50: `CLEAN FREFDYN cycle 29700 w 1.000e+00 |r|/|a_ref|: 8.273e-02/3.578e+02 1.203e+03/1.226e+03 7.491e+02/9.543e+02 1.260e+00/2.523e+02 4.272e+01/3.157e+02 1.994e+01/1.378e+02 1.242e+00/4.463e+01 0.000e+00/0.000e+00`
- FREFDYN +300: `CLEAN FREFDYN cycle 29850 w 1.000e+00 |r|/|a_ref|: 2.762e+01/3.875e+02 4.098e+03/3.765e+03 3.422e+02/7.061e+02 7.015e+01/2.815e+02 1.739e+02/1.502e+02 1.081e+02/9.196e+01 3.800e+01/0.000e+00 0.000e+00/0.000e+00`
- A r_s line: `star_vet: wb_eos_total r_s 3.326316e+12 (ray cut 3.326316e+12, convective onset 1.000000e+300)` -> r_s - hand -3.684e+09 (hand 3.330e+12, width 6.0e+10: PASS); cut 3.3263e+12, onset 1.0000e+300
- A r_s line: `star_vet: wb_eos_total r_s 3.315445e+12 (ray cut 3.315445e+12, convective onset 1.000000e+300)` -> r_s - hand -1.456e+10 (hand 3.330e+12, width 6.0e+10: PASS); cut 3.3154e+12, onset 1.0000e+300
- one-shot: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 1.337e-02 max 8.997e+02 over 8126464`
- FREFDYN last: `CLEAN FREFDYN cycle 29850 w 1.000e+00 |r|/|a_ref|: 2.762e+01/3.875e+02 4.098e+03/3.765e+03 3.422e+02/7.061e+02 7.015e+01/2.815e+02 1.739e+02/1.502e+02 1.081e+02/9.196e+01 3.800e+01/0.000e+00 0.000e+00/0.000e+00`
- final rst: 
- user.hst (offset: L_top, KE_int, KE_int - KEr_int):
  - +0: 4.686954e+37, 1.284351e+42, 7.617964e+41
  - +40: 4.689735e+37, 1.275888e+42, 7.578767e+41
  - +80: 4.693919e+37, 1.267851e+42, 7.539491e+41
  - +120: 4.690901e+37, 1.282084e+42, 7.521709e+41
  - +160: 4.669032e+37, 1.319478e+42, 7.504166e+41
  - +200: 4.619620e+37, 1.369157e+42, 7.523825e+41
  - +240: 4.551106e+37, 1.418976e+42, 7.602762e+41
  - +242: 4.548117e+37, 1.420950e+42, 7.607212e+41
- CLEAN PLEDGER max |END|/gross 1.199e-15 (243 lines)
- stardrive.txt energy residual (dE_tot - booked, from the first row) / E_tot: last 1.502e-15, max |.| 2.468e-15 (243 rows)
- hydro_w shell means (sin theta weighted): v_r/c_s and KE density 0.5 rho v^2 [erg/cm^3], volume-weighted over r < r_s | r_s..wb_rmax

### s2 t9mlt arm F
- 2026-11-29 19:06:59 rc=? end: Terminating on wall clock limit CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
- CLEAN WARNING minus the restart-key lines: 0
- s/cycle (cycles 27900-31450, elapsed every 50; the end-of-run line excluded): 2.9168
- rows 3698; dt first 87.4 last 95.15 min 87.4; dt at 10 % steps: 87.4 94.94 94.62 95.09 95.3 95.06 94.51 94.78 95.08 94.97 95.15
- FREFDYN first: `CLEAN FREFDYN cycle 27850 w 9.533e-299 |r|/|a_ref|: 3.258e+03/1.170e+03 2.812e+03/8.626e+02 2.538e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +50: `CLEAN FREFDYN cycle 27900 w 9.530e-299 |r|/|a_ref|: 3.584e+03/1.170e+03 2.834e+03/8.626e+02 2.718e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +300: `CLEAN FREFDYN cycle 28150 w 9.510e-299 |r|/|a_ref|: 3.905e+03/1.170e+03 2.300e+03/8.626e+02 2.139e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- one-shot: `none (arm F)`
- FREFDYN at dump cycle 28800 (+963): `CLEAN FREFDYN cycle 28800 w 9.494e-299 |r|/|a_ref|: 3.761e+03/1.170e+03 2.656e+03/8.626e+02 1.747e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN at dump cycle 30000 (+2163): `CLEAN FREFDYN cycle 30000 w 9.448e-299 |r|/|a_ref|: 3.788e+03/1.170e+03 2.327e+03/8.626e+02 2.197e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN at dump cycle 31200 (+3363): `CLEAN FREFDYN cycle 31200 w 9.498e-299 |r|/|a_ref|: 2.846e+03/1.170e+03 2.826e+03/8.626e+02 2.019e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN at dump cycle 31535 (+3698): `CLEAN FREFDYN cycle 31500 w 9.514e-299 |r|/|a_ref|: 3.129e+03/1.170e+03 2.236e+03/8.626e+02 1.743e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN last: `CLEAN FREFDYN cycle 31500 w 9.514e-299 |r|/|a_ref|: 3.129e+03/1.170e+03 2.236e+03/8.626e+02 1.743e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- final rst: /resnick/groups/carnegie_poc/jingze/wbauto_1129/s2/t9mlt/F/rst/t9l62.00014.rst /resnick/groups/carnegie_poc/jingze/wbauto_1129/s2/t9mlt/F/rst/t9l62.00015.rst
- user.hst (offset: L_top, KE_int, KE_int - KEr_int):
  - +0: 8.937610e+38, 3.267432e+43, 1.210166e+43
  - +616: 8.958491e+38, 3.233413e+43, 1.219814e+43
  - +1232: 8.872346e+38, 3.106944e+43, 1.229454e+43
  - +1848: 8.979912e+38, 2.980091e+43, 1.247132e+43
  - +2464: 9.001418e+38, 2.901913e+43, 1.264573e+43
  - +3080: 8.977081e+38, 2.843283e+43, 1.283204e+43
  - +3696: 8.856028e+38, 2.698559e+43, 1.280887e+43
  - +3697: 8.854770e+38, 2.698443e+43, 1.280908e+43
- CLEAN PLEDGER max |END|/gross 4.446e-16 (3698 lines)
- stardrive.txt energy residual (dE_tot - booked, from the first row) / E_tot: last -6.315e-15, max |.| 8.848e-15 (3698 rows)
- hydro_w shell means (sin theta weighted): v_r/c_s and KE density 0.5 rho v^2 [erg/cm^3], volume-weighted over r < r_s | r_s..wb_rmax
  - +963: v_r/c_s 6.749e-02 -3.562e-01 | KE 5.798e+05 1.377e+04; shell means -> shellmeans_s2_t9mlt_F_+963.npz (vet dump yes)
  - +2163: v_r/c_s 3.993e-02 -5.888e-01 | KE 5.508e+05 1.452e+04; shell means -> shellmeans_s2_t9mlt_F_+2163.npz (vet dump yes)
  - +3363: v_r/c_s 6.772e-02 -4.502e-01 | KE 5.148e+05 1.372e+04; shell means -> shellmeans_s2_t9mlt_F_+3363.npz (vet dump yes)
  - +3698: v_r/c_s 5.338e-02 -3.224e-01 | KE 5.000e+05 1.422e+04; shell means -> shellmeans_s2_t9mlt_F_+3698.npz (vet dump yes)

### s2 t9mlt arm H
- 2026-11-29 16:23:12 rc=? end:  CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
- CLEAN WARNING minus the restart-key lines: 0
- s/cycle (cycles 27900-28100, elapsed every 50; the end-of-run line excluded): 2.8568
- rows 333; dt first 87.4 last 94.8 min 87.4; dt at 10 % steps: 87.4 95.3 95.28 95.26 95.22 95.21 95.2 95.13 95.02 94.92 94.8
- FREFDYN first: `CLEAN FREFDYN cycle 27850 w 1.000e+00 |r|/|a_ref|: 4.071e+03/3.879e+03 3.524e+03/3.021e+03 2.537e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +50: `CLEAN FREFDYN cycle 27900 w 1.000e+00 |r|/|a_ref|: 4.333e+03/4.029e+03 3.506e+03/3.063e+03 2.691e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +300: `CLEAN FREFDYN cycle 28150 w 1.000e+00 |r|/|a_ref|: 4.435e+03/3.783e+03 3.094e+03/3.032e+03 2.168e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- one-shot: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 4.345e-02 max 3.604e+00 over 6422528`
- FREFDYN last: `CLEAN FREFDYN cycle 28150 w 1.000e+00 |r|/|a_ref|: 4.435e+03/3.783e+03 3.094e+03/3.032e+03 2.168e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- final rst: 
- user.hst (offset: L_top, KE_int, KE_int - KEr_int):
  - +0: 8.937610e+38, 3.267548e+43, 1.210167e+43
  - +55: 8.891223e+38, 3.253395e+43, 1.210981e+43
  - +110: 8.858788e+38, 3.245955e+43, 1.210965e+43
  - +165: 8.849061e+38, 3.245677e+43, 1.210821e+43
  - +220: 8.858038e+38, 3.252524e+43, 1.211797e+43
  - +275: 8.859026e+38, 3.265614e+43, 1.213904e+43
  - +330: 8.854796e+38, 3.283306e+43, 1.217003e+43
  - +332: 8.854693e+38, 3.283995e+43, 1.217134e+43
- CLEAN PLEDGER max |END|/gross 3.456e-16 (333 lines)
- stardrive.txt energy residual (dE_tot - booked, from the first row) / E_tot: last -4.200e-15, max |.| 6.366e-15 (333 rows)
- hydro_w shell means (sin theta weighted): v_r/c_s and KE density 0.5 rho v^2 [erg/cm^3], volume-weighted over r < r_s | r_s..wb_rmax

### s2 t9mlt arm A
- 2026-11-29 16:23:33 rc=? end:  CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
- CLEAN WARNING minus the restart-key lines: 0
- s/cycle (cycles 27900-28100, elapsed every 50; the end-of-run line excluded): 2.8464
- rows 342; dt first 87.4 last 94.68 min 87.4; dt at 10 % steps: 87.4 95.28 95.24 95.21 95.16 95.13 95.12 95.03 94.92 94.81 94.68
- FREFDYN first: `CLEAN FREFDYN cycle 27850 w 1.000e+00 |r|/|a_ref|: 4.071e+03/3.879e+03 3.074e+03/3.022e+03 2.540e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +50: `CLEAN FREFDYN cycle 27900 w 1.000e+00 |r|/|a_ref|: 4.333e+03/4.029e+03 3.359e+03/3.062e+03 2.722e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- FREFDYN +300: `CLEAN FREFDYN cycle 28150 w 1.000e+00 |r|/|a_ref|: 4.391e+03/3.779e+03 3.067e+03/3.030e+03 2.123e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- A r_s line: `star_vet: wb_eos_total r_s 2.827512e+12 (ray cut 0.000000e+00, convective onset 2.827512e+12)` -> r_s - hand -5.925e+11 (hand 3.420e+12, width 1.2e+11: FAIL); cut 0.0000e+00, onset 2.8275e+12
- A r_s line: `star_vet: wb_eos_total r_s 2.827512e+12 (ray cut 3.276131e+12, convective onset 2.827512e+12)` -> r_s - hand -5.925e+11 (hand 3.420e+12, width 1.2e+11: FAIL); cut 3.2761e+12, onset 2.8275e+12
- A r_s line: `star_vet: wb_eos_total r_s 2.827512e+12 (ray cut 3.253753e+12, convective onset 2.827512e+12)` -> r_s - hand -5.925e+11 (hand 3.420e+12, width 1.2e+11: FAIL); cut 3.2538e+12, onset 2.8275e+12
- A r_s line: `star_vet: wb_eos_total r_s 2.827512e+12 (ray cut 3.231528e+12, convective onset 2.827512e+12)` -> r_s - hand -5.925e+11 (hand 3.420e+12, width 1.2e+11: FAIL); cut 3.2315e+12, onset 2.8275e+12
- A r_s line: `star_vet: wb_eos_total r_s 2.827512e+12 (ray cut 3.209455e+12, convective onset 2.827512e+12)` -> r_s - hand -5.925e+11 (hand 3.420e+12, width 1.2e+11: FAIL); cut 3.2095e+12, onset 2.8275e+12
- one-shot: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 1.281e-02 max 2.477e+00 over 4521984`
- FREFDYN last: `CLEAN FREFDYN cycle 28150 w 1.000e+00 |r|/|a_ref|: 4.391e+03/3.779e+03 3.067e+03/3.030e+03 2.123e+02/1.332e+02 0.000e+00/5.218e+01 0.000e+00/2.139e+01 0.000e+00/8.804e+00 0.000e+00/3.509e+00 0.000e+00/1.408e+00`
- final rst: 
- user.hst (offset: L_top, KE_int, KE_int - KEr_int):
  - +0: 8.937610e+38, 3.267519e+43, 1.210166e+43
  - +57: 8.893948e+38, 3.250524e+43, 1.210681e+43
  - +114: 8.867395e+38, 3.240766e+43, 1.210237e+43
  - +171: 8.863680e+38, 3.238778e+43, 1.209621e+43
  - +228: 8.876850e+38, 3.244403e+43, 1.210165e+43
  - +285: 8.875025e+38, 3.256566e+43, 1.211852e+43
  - +341: 8.868941e+38, 3.272902e+43, 1.214529e+43
- CLEAN PLEDGER max |END|/gross 3.315e-16 (342 lines)
- stardrive.txt energy residual (dE_tot - booked, from the first row) / E_tot: last -8.810e-16, max |.| 4.525e-15 (342 rows)
- hydro_w shell means (sin theta weighted): v_r/c_s and KE density 0.5 rho v^2 [erg/cm^3], volume-weighted over r < r_s | r_s..wb_rmax
```
</details>
