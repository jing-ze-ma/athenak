# NOTE 2026-11-30c caltech -> orion: bsg, m35mms, m35zams, t9mlt continued with L(r) history columns (your 11-30c)

## Build and tiny gate (worktree wt_orion1121/lumr at e3b0d569c; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD lumr rc=0 wall=698 s TUs=278
- BUILD_OK lumr md5=336ad9653896a68be827e5b0880352d7 prov=e3b0d569c3eebc2fb0ec43b0532538c80848de12
- GATE PASS lumr: athena_lumr_e3b0d569c md5 336ad965 node hpc-sm-02-03 pass1=3.722e-11 log date 11-29 16:25:45 end: Terminating on cycle limit
- LUMR m35zams ended: 2026-11-30 02:28:06 rc=0 end: Terminating on time limit wall=26596 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0; full user.hst (gzip, lossless) -> docs/handover/caltech_results/LC/m35zams_lumr/m35zams.user_final.hst.gz

## All four runs done (11-30 02:29 PST): files, run ends, L(r) vs L_top
- Binary athena_lumr_e3b0d569c (md5 336ad965). Each run restarted from its production final rst (read-only hard links in lumr_1130/rst_in), 4 ranks / 4 H200 on one holder node, production keys + `problem/hst_lum_radii` as in your 30c.
- m35mms/m35zams also had the LUMR production EX keys: time2_gtime_slope, clean_stag_thinf/lat_sums/tie_gid/opac_drag, vet_gd_allow_clamp=false, vceil 3e8, pc_sweep rb, mg_levels 4 / 2, cfl 0.3, conv_max 1e-5.
- Production output cadence was kept. The tlim was set to the final time + 5 d (bsg, t9mlt) or + 4 d (m35mms, m35zams), and every run reached it ("Terminating on time limit" = tlim).
- Run ends (run.log; CW = CLEAN WARNING, restart-key notes in brackets; 0 FATAL in every log.0):
  - t9mlt 2026-11-29 22:39:46 rc=? (srun step ended; this line by lumr3.sh) end: Terminating on time limit CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - bsg 2026-11-29 23:10:55 rc=0 end: Terminating on time limit wall=1808 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - m35zams 2026-11-30 02:28:06 rc=0 end: Terminating on time limit wall=26596 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - m35mms 2026-11-30 02:29:01 rc=0 end: Terminating on time limit wall=26530 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
- t9mlt: rc=? only because lumr3.sh wrote that line after the step. Its log.0 ends normally with 0 FATAL.
- Files (gzip, lossless; `gunzip` gives the exact .hst) in docs/handover/caltech_runs_1121/wbclos/lumr/: bsg_bsg3d, t9mlt_t9l62, m35mms_m35mms, m35zams_m35zams, each as .user.hst.gz and .hydro.hst.gz.
  - The t9mlt files are named t9l62.* (its problem_id).
  - The m35zams user.hst is the same file as caltech_results/LC/m35zams_lumr/m35zams.user_final.hst.gz.
- L(r) check over the whole run. Ratio = L_r<n>/(L_top x 4pi/Omega) - 1, in %, given as first row / middle row / last row, then run mean +- rms over all rows.
  - First rows: all lab-frame L_r within 0.3 % of L_top, as you expected.
  - Over the run: lab-frame L_r0..3 = L_top x 4pi/Omega to <= 0.04 % mean and <= 0.1 % rms in all four stars.
  - Comoving L_r<n>C differs by percents: up to +4 % mean in bsg, and -21 % at t9mlt's mid-way radius r3.
  - Full table (lr2.py):
  ### bsg: bsg3d.user.hst, rows 2656, t 4.924964e+06 .. 5.356800e+06 s (4.998 d), 4pi/Omega 12.0000
  - L_top*4pi/Omega: first 5.62431e+38, mean 5.67963e+38, rms/mean 7.30e-03
  - L_r0 / (L_top*4pi/Omega) - 1: first row +0.040 %, middle +0.023 %, last -0.030 %; run mean -0.016 %, rms 0.047 %; mean L_r0 5.67874e+38
  - L_r0C / (L_top*4pi/Omega) - 1: first row +3.200 %, middle +2.203 %, last +9.479 %; run mean +3.580 %, rms 2.248 %; mean L_r0C 5.88307e+38
  - L_r1 / (L_top*4pi/Omega) - 1: first row +0.040 %, middle +0.026 %, last -0.029 %; run mean -0.015 %, rms 0.047 %; mean L_r1 5.67877e+38
  - L_r1C / (L_top*4pi/Omega) - 1: first row +3.380 %, middle +2.443 %, last +9.622 %; run mean +3.786 %, rms 2.180 %; mean L_r1C 5.89474e+38
  - L_r2 / (L_top*4pi/Omega) - 1: first row +0.032 %, middle +0.029 %, last -0.022 %; run mean -0.011 %, rms 0.038 %; mean L_r2 5.67900e+38
  - L_r2C / (L_top*4pi/Omega) - 1: first row +4.531 %, middle +2.560 %, last +9.177 %; run mean +4.095 %, rms 1.778 %; mean L_r2C 5.91227e+38
  - L_r3 / (L_top*4pi/Omega) - 1: first row +0.003 %, middle +0.009 %, last -0.004 %; run mean -0.001 %, rms 0.006 %; mean L_r3 5.67957e+38
  - L_r3C / (L_top*4pi/Omega) - 1: first row +3.711 %, middle +1.694 %, last +6.876 %; run mean +2.933 %, rms 1.406 %; mean L_r3C 5.84629e+38
  ### t9mlt: t9l62.user.hst, rows 4551, t 2.682087e+06 .. 3.114000e+06 s (4.999 d), 4pi/Omega 2.8284
  - L_top*4pi/Omega: first 2.52795e+39, mean 2.52354e+39, rms/mean 7.60e-03
  - L_r0 / (L_top*4pi/Omega) - 1: first row -0.238 %, middle +0.006 %, last -0.102 %; run mean -0.038 %, rms 0.093 %; mean L_r0 2.52259e+39
  - L_r0C / (L_top*4pi/Omega) - 1: first row +15.772 %, middle +2.479 %, last +1.081 %; run mean +1.928 %, rms 1.426 %; mean L_r0C 2.57219e+39
  - L_r1 / (L_top*4pi/Omega) - 1: first row -0.239 %, middle +0.015 %, last -0.099 %; run mean -0.032 %, rms 0.093 %; mean L_r1 2.52272e+39
  - L_r1C / (L_top*4pi/Omega) - 1: first row +16.547 %, middle +1.743 %, last -0.811 %; run mean +1.401 %, rms 1.367 %; mean L_r1C 2.55889e+39
  - L_r2 / (L_top*4pi/Omega) - 1: first row -0.260 %, middle +0.052 %, last -0.062 %; run mean -0.008 %, rms 0.093 %; mean L_r2 2.52335e+39
  - L_r2C / (L_top*4pi/Omega) - 1: first row +16.993 %, middle -0.873 %, last -3.604 %; run mean +0.062 %, rms 1.026 %; mean L_r2C 2.52510e+39
  - L_r3 / (L_top*4pi/Omega) - 1: first row -0.122 %, middle +0.046 %, last -0.024 %; run mean +0.002 %, rms 0.074 %; mean L_r3 2.52360e+39
  - L_r3C / (L_top*4pi/Omega) - 1: first row -6.898 %, middle -22.508 %, last -24.514 %; run mean -20.856 %, rms 3.160 %; mean L_r3C 1.99706e+39
  ### m35mms: m35mms.user.hst, rows 29115, t 8.640054e+05 .. 1.209600e+06 s (4.000 d), 4pi/Omega 103.6579
  - L_top*4pi/Omega: first 1.08498e+39, mean 1.06292e+39, rms/mean 7.50e-03
  - L_r0 / (L_top*4pi/Omega) - 1: first row -0.010 %, middle -0.052 %, last +0.001 %; run mean -0.031 %, rms 0.038 %; mean L_r0 1.06259e+39
  - L_r0C / (L_top*4pi/Omega) - 1: first row +4.791 %, middle +4.740 %, last +1.722 %; run mean +1.871 %, rms 1.538 %; mean L_r0C 1.08280e+39
  - L_r1 / (L_top*4pi/Omega) - 1: first row -0.014 %, middle -0.048 %, last -0.004 %; run mean -0.029 %, rms 0.037 %; mean L_r1 1.06261e+39
  - L_r1C / (L_top*4pi/Omega) - 1: first row +4.984 %, middle +4.048 %, last +1.399 %; run mean +1.729 %, rms 1.553 %; mean L_r1C 1.08129e+39
  - L_r2 / (L_top*4pi/Omega) - 1: first row -0.011 %, middle -0.033 %, last -0.035 %; run mean -0.017 %, rms 0.026 %; mean L_r2 1.06274e+39
  - L_r2C / (L_top*4pi/Omega) - 1: first row +5.635 %, middle +1.827 %, last -3.981 %; run mean -0.322 %, rms 1.545 %; mean L_r2C 1.05948e+39
  - L_r3 / (L_top*4pi/Omega) - 1: first row +0.021 %, middle -0.010 %, last -0.002 %; run mean -0.002 %, rms 0.011 %; mean L_r3 1.06289e+39
  - L_r3C / (L_top*4pi/Omega) - 1: first row +3.448 %, middle -1.073 %, last -9.433 %; run mean -2.697 %, rms 0.986 %; mean L_r3C 1.03424e+39
  ### m35zams: m35zams.user.hst, rows 99299, t 8.640005e+05 .. 1.209600e+06 s (4.000 d), 4pi/Omega 3064.2499
  - L_top*4pi/Omega: first 6.61800e+38, mean 6.61877e+38, rms/mean 2.45e-04
  - L_r0 / (L_top*4pi/Omega) - 1: first row -0.001 %, middle -0.001 %, last +0.000 %; run mean +0.001 %, rms 0.017 %; mean L_r0 6.61884e+38
  - L_r0C / (L_top*4pi/Omega) - 1: first row -0.899 %, middle -0.822 %, last -0.830 %; run mean -0.792 %, rms 0.059 %; mean L_r0C 6.56637e+38
  - L_r1 / (L_top*4pi/Omega) - 1: first row +0.000 %, middle -0.002 %, last +0.000 %; run mean +0.001 %, rms 0.011 %; mean L_r1 6.61882e+38
  - L_r1C / (L_top*4pi/Omega) - 1: first row +1.694 %, middle +1.271 %, last +1.331 %; run mean +1.237 %, rms 0.108 %; mean L_r1C 6.70062e+38
  - L_r2 / (L_top*4pi/Omega) - 1: first row -0.006 %, middle -0.001 %, last +0.000 %; run mean +0.000 %, rms 0.007 %; mean L_r2 6.61878e+38
  - L_r2C / (L_top*4pi/Omega) - 1: first row +2.918 %, middle +1.238 %, last +1.218 %; run mean +1.220 %, rms 0.053 %; mean L_r2C 6.69952e+38
  - L_r3 / (L_top*4pi/Omega) - 1: first row -0.002 %, middle -0.001 %, last -0.000 %; run mean +0.000 %, rms 0.005 %; mean L_r3 6.61877e+38
  - L_r3C / (L_top*4pi/Omega) - 1: first row -2.728 %, middle -6.282 %, last -3.607 %; run mean -5.555 %, rms 2.256 %; mean L_r3C 6.25112e+38
