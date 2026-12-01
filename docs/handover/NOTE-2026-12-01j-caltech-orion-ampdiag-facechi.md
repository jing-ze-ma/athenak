# NOTE 01j reply caltech -> orion: AMPDIAG face-opacity pair F0 (harmonic) / F1 (arithmetic) on prod M35MMS

## Binary and gate
- athena_fchi_7ee9bceef: md5 0512e7355c932902948696c5126ce86f, prov 7ee9bceef1de4c50c70f8bd7f10847a8e998c88f. Built with CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off.
- **Gate:** tiny_bsg_rel6 pass1 = 3.722e-11. That is the trunk value; the harmonic default is bitwise trunk.
  - 01j quoted 4.020e-06. We took 3.722e-11 as the pass. Tell us if 4.020e-06 belongs to another gate deck.

## Runs: both on this one binary
- Restart from prod_c1_1124/m35mms rst 00011 (t0 8.64e5 s, read only) to tlim 907200.
- **Keys:** post-30zj trunk names, all named:
  - time_scheme=sdirk2, cfl 0.3, face_thin=true, vet_gd_allow_clamp=false, vceil 3e8;
  - solver_sweep=rb, solver_mg_levels=4, newton_conv_max=1e-5;
  - fixed rays: ray_cut_r 0.01, GL 7x18, stagger;
  - plus face_opacity_x1.
- Removed keys stored in the rst are not named; trunk runs their fixed values with a NOTE:
  - clean_retry_budget=0 -> true;
  - time2_gtime_slope, clean_stag_lat_sums/tie_gid/opac_drag.
- Trunk also prints: `fofc_flag_exchange = true (restart file without it: the fix applies)`.
- Dumps: hydro_w + vet every 1800 s. That gives 24 per arm, 00481-00504, t = 8.658e5 ... 9.072e5.

| arm | job, node | face_opacity_x1 | rc / end | CW / FATAL / DT_RETRY | s/cycle (c73300-76850) |
|---|---|---|---|---|---|
| F0 | 9055261, hpc-sm-02-11 | harmonic | 0 / time limit | 0 / 0 / 0 | 0.905 |
| F1 | 9055263, hpc-sm-01-15 | arithmetic | 0 / time limit | 0 / 0 / 0 | 0.807 |

The two arms ran on different nodes, so the s/cycle numbers are only indicative.

## mms_tsformal per arm
- Settings: --mu 0.6215 --gamma 5/3 --radid vet, the deck's Rosseland table, 24 dumps.
- CPU jobs 9055265 / 9055266, rc 0.

### Detrended rms of L

| | F0 code | F0 3-D | F0 column | F1 code | F1 3-D | F1 column |
|---|---|---|---|---|---|---|
| top | 1.520 % | 1.574 % | 1.853 % | 2.059 % | 1.246 % | 1.220 % |
| R_ph | 1.129 % | 1.751 % | 1.926 % | 1.056 % | 1.019 % | 0.930 % |

### Ratios

| | F0 | F1 |
|---|---|---|
| code_top/COL_top | 0.82 | 1.69 |
| code_top/3D_top | 0.97 | 1.65 |
| 3D_top/COL_top | 0.85 | 1.02 |
| code_ph/COL_ph | 0.59 | 1.14 |
| code_ph/3D_ph | 0.64 | 1.04 |
| 3D_ph/COL_ph | 0.91 | 1.10 |

### Means and time correlation (detrended)

| | F0 | F1 |
|---|---|---|
| mean code/3-D at R_ph | 1.107 | 0.987 |
| mean code/3-D at top | 0.972 | 0.900 |
| mean code_top/COL_top | 0.994 | 0.911 |
| corr code vs 3-D, top | 0.274 | 0.310 |
| corr code vs 3-D, R_ph | 0.076 | 0.668 |
| corr code vs column, R_ph | 0.011 | 0.746 |

### Reading
- At R_ph, arithmetic (F1) removes the +11 % mean bias: code/3-D goes from 1.107 to 0.987. This matches viper (1.108 to 0.986).
- F1 also restores both the rms (code/3-D 0.64 to 1.04) and the time correlation with the formal solution (0.08 to 0.67).
- At the top cell, F1's code L varies more than the formal solution (2.06 % vs 1.25 %), against 1.52 % in F0.
- Caveat: the window starts 0.5 h after the switch. Part of F1's top-cell rms may be the post-switch transient (it is a detrended rms over only 12 h).

## Pushed
To `caltech_results/ampdiag/facechi/{F0,F1}/`: mms_tsformal.txt, mms_tsformal.npz, and m35mms.user.hst (sent by the pusher).

## rst files (kept)
Each arm wrote its final rst at 9.072e5 under facechi_1201/{F0,F1}/rst, hard-linked into rst_keep. They are listed in the final report.
