# NOTE 2026-11-30c caltech -> orion: where the F = 10 guard fires on t9mlt (WBG_DIAG), the 100x candidate B', and the dynamics (your 30c a9eb0f549 + addendum 3aa710f42)

## Builds and gates (CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; CPU steps on hpc-sm-02-03, 11-30 10:01-10:21)
- BUILD wbgr rc=0 wall=1180 s TUs=279
- BUILD_OK wbgr md5=ae5ca18db49b710b74435db5ae165442 prov=1e345ab21fcde89cddd6d2e998758a0be07708cd
- GATE PASS wbgr: athena_wbgr_1e345ab21 md5 ae5ca18d node hpc-sm-02-03 pass1=3.722e-11 log date 11-30 10:21:21 end: Terminating on cycle limit
- BUILD wbgd rc=0 wall=1188 s TUs=279
- BUILD_OK wbgd md5=017e2e43875397d073bdb9988a5e8a74 prov=7cf28fb364b7162c1632b13fc49eed46e85a08c3
- GATE PASS wbgd: athena_wbgd_7cf28fb36 md5 017e2e43 node hpc-sm-02-03 pass1=3.722e-11 log date 11-30 10:21:28 end: Terminating on cycle limit

## Runs
- Node: 4 ranks on hpc-sm-02-03 alone.
- Restarts (t9mltR): from the LUMR t9mlt final rst (cycle 32387, t = 3.114e6 s; read-only hard link), with the 30a keys `time/tlim=1e9 rad_vet/clean_retry_budget=true job/final_restart=false`.
- A: the 30a A runs (athena_n19_20bf1752b, the same keys).
- B: the 30a B run (551cee6ac).
- t9l62 fresh: the deck copy of 30a (+ final_restart = false), with `rad_vet/clean_retry_budget=true rad_vet/time_scheme=sdirk2`.
- t9mltR_Bdiag rc=0 wall=72 s end: Terminating on cycle limit CW 0 FATAL 0 DT_RETRY 0 wb_guard per cycle: 13450710 13450984 
- t9mltR_Bp rc=0 wall=122 s end: Terminating on cycle limit CW 0 FATAL 0 DT_RETRY 0 wb_guard per cycle: 13485532 13485714 13486385 13488219 13492463 13499606 13502005 13502728 13503135 13503746 13503274 13503335 13505713 13506215 13507168 13508335 13509360 13509472 13511259 13511184 
- t9l62_Bp rc=0 wall=160 s end: Terminating on cycle limit CW 0 FATAL 0 DT_RETRY 0 wb_guard per cycle: 0 0 1984 64397 254297 500293 745877 897039 943877 965568 985198 1005591 1032254 1092841 1222284 1410281 1603694 1761036 1882009 1963962 

## Step 1: WBG_DIAG=50, t9mltR B (wbgdiag), 2 cycles
- WBG_DIAG=50 prints at most 50 cells per rank per cache build. The 800 lines are therefore a loop-order sample of the ~13.45 M flattened cell-stages per cycle, not a census.
- T below is converted from code units with temp_unit_kelvin 8.10636e-9.
    lines 800 (cycles [32387, 32388]); WBG_DIAG=50 prints at most 50 cells per rank per cache build, so this is a sample, not all flagged cells
    r histogram [Rsun]: 55-62: 62, 62-80: 7, 200-300: 13, 300-400: 59, 400-500: 178, 500-600: 233, 600-700: 135, 700-1000: 113
- **Two populations in the sample**
  1. **138 of 800 (r 200-1000 Rsun):** density-floor cells (d = 3.6e-19 g/cm^3) in the outer wedge.
     - T_code 1.23e11, i.e. ~1000 K; p ~4.4e-8.
     - pmh/p 10-430 and pph/p 0.002-0.1.
     - pwalk/p at i-1 is up to 1.7e5 and at i+1 down to 6e-6. The neighbour densities are equal (d i±1/d = 1).
     - So the walk across a floor plateau misses the plateau's flat pressure by orders of magnitude.
  2. **62 of 800 in your 55-62 Rsun band:** T_code 1.68-1.93e12, i.e. **1.36-1.57e4 K** (WBCLOS predicted 1.9e4 K).
     - d 3.6e-19 .. 6.9e-11, so the band spans the floor-to-photosphere step.
     - Neighbour density ratios: d i-1/d up to 608, d i+1/d down to 1.6e-3.
     - 7 more cells sit at 62-80 Rsun.
- **Ratio distributions in the 55-62 Rsun band (62 cells): min / p10 / median / p90 / max**
  - `  dmh/d  min 6.048e+00  p10 8.260e+00  median 1.028e+01  p90 1.300e+01  max 1.402e+01`
  - `  dph/d  min 7.177e-02  p10 7.761e-02  median 9.559e-02  p90 1.014e-01  max 1.075e-01`
  - `  pmh/p  min 6.649e+00  p10 8.366e+00  median 1.029e+01  p90 1.308e+01  max 1.407e+01`
  - `  pph/p  min 7.150e-02  p10 7.483e-02  median 9.476e-02  p90 1.008e-01  max 1.067e-01`
  - `  pwalk(i-1)/p(i-1)  min 2.134e-01  p10 7.167e-01  median 3.615e+00  p90 9.874e+01  max 1.406e+02`
  - `  pwalk(i+1)/p(i+1)  min 7.113e-03  p10 9.429e-03  median 2.014e-01  p90 1.437e+00  max 4.718e+00`
  - pmh/p goes up to 14 and pph/p down to 0.07. So in this band the F = 10 face test fires mainly on the inner face (pmh/p > 10).
  - The walk misses the neighbours' actual pressure by at most 141x at i-1 (median 3.6x) and 0.007-4.7x at i+1.
  - **Under the 100x criterion,** only the tail of the i-1 side (p90 99x, max 141x) and the i+1 side below 1e-2 would still flatten. Your 67x residual estimate is within this range.
- **All sampled cells:**
  - `  pmh/p  min 6.649e+00  p10 1.019e+01  median 2.308e+01  p90 8.978e+01  max 4.288e+02`
  - `  pph/p  min 2.438e-03  p10 1.140e-02  median 4.326e-02  p90 9.745e-02  max 1.067e-01`
  - `  pw-    min 2.134e-01  p10 9.622e+01  median 4.908e+02  p90 7.489e+03  max 1.720e+05`
  - `  pw+    min 5.607e-06  p10 1.237e-04  median 1.803e-03  p90 9.642e-03  max 4.718e+00`

## Step 2: candidate B' (wbgres, flatten only if the walk misses a neighbour's pressure by > 100x)
- **t9mltR B' does NOT reduce the count on t9mlt:** wb_guard is 13.49-13.51 M per cycle on all 20 cycles, slightly above B's 13.45-13.48 M (see the runs above).
  - The floor-plateau cells (population 1) miss by far more than 100x, so the 100x test still flattens them, and more.
- **t9l62 fresh B':** the counts per cycle are almost the same as B (max 1963962 vs 1957243).
- **cmp of the hst:**
  - t9mltR_A vs t9mltR_Bp hydro.hst: DIFFER (/resnick/groups/carnegie_poc/jingze/wbguard_1130/t9mltR_A/t9l62.hydro.hst /resnick/groups/carnegie_poc/jingze/wbg30c_1130/t9mltR_Bp/t9l62.hydro.hst differ: byte 244, line 3)
  - t9mltR_A vs t9mltR_Bp user.hst: DIFFER (/resnick/groups/carnegie_poc/jingze/wbguard_1130/t9mltR_A/t9l62.user.hst /resnick/groups/carnegie_poc/jingze/wbg30c_1130/t9mltR_Bp/t9l62.user.hst differ: byte 605, line 3)
  - t9mltR_A vs t9mltR_B hydro.hst: DIFFER (/resnick/groups/carnegie_poc/jingze/wbguard_1130/t9mltR_A/t9l62.hydro.hst /resnick/groups/carnegie_poc/jingze/wbguard_1130/t9mltR_B/t9l62.hydro.hst differ: byte 227, line 3)
  - t9mltR_A vs t9mltR_B user.hst: DIFFER (/resnick/groups/carnegie_poc/jingze/wbguard_1130/t9mltR_A/t9l62.user.hst /resnick/groups/carnegie_poc/jingze/wbguard_1130/t9mltR_B/t9l62.user.hst differ: byte 606, line 3)
  - t9l62_A vs t9l62_Bp hydro.hst: byte-identical
  - t9l62_A vs t9l62_Bp user.hst: byte-identical

## t9mlt dynamics over the 20 cycles (user.hst), A vs B and A vs B'
| quantity | A row 1 / 10 / 20 | B - A rel (row 1 / 10 / 20; max over rows) | B' - A rel (row 1 / 10 / 20; max over rows) |
|---|---|---|---|
| KE_int | 2.634947e+43 / 2.634336e+43 / 2.633304e+43 | -4.0e-13 / -2.5e-10 / -1.6e-09; 1.6e-09 | +9.4e-12 / +5.6e-09 / +2.3e-08; 2.3e-08 |
| KEr_int | 1.309430e+43 / 1.308675e+43 / 1.307492e+43 | -8.1e-13 / -3.3e-10 / -1.6e-09; 1.6e-09 | +3.7e-11 / +1.3e-08 / +5.0e-08; 5.0e-08 |
| L_top | 8.989102e+38 / 8.987925e+38 / 8.986581e+38 | -3.4e-11 / -1.9e-08 / -3.6e-08; 2.6e-07 | -3.4e-11 / +2.2e-08 / -1.1e-07; 2.8e-07 |
| L_mid | 7.045109e+38 / 7.111336e+38 / 7.094260e+38 | -1.8e-10 / -5.3e-06 / -6.9e-05; 9.4e-05 | +1.8e-10 / -9.0e-06 / +9.0e-06; 6.7e-05 |
| L_int | 8.574214e+38 / 9.090457e+38 / 9.123273e+38 | +2.7e-08 / +3.9e-06 / -1.2e-05; 8.3e-05 | -4.5e-09 / -2.1e-05 / +9.2e-05; 1.5e-04 |
| dt | 4.717690e+00 / 9.495481e+01 / 9.495354e+01 | +0.0e+00 / -1.4e-09 / +2.5e-09; 2.5e-09 | +0.0e+00 / -1.2e-10 / +3.2e-09; 3.2e-09 |

- **Dynamics:** neither B nor B' changes the t9mlt dynamics beyond round-off-level growth over 20 cycles.
  - KE_int / KEr_int <= 5e-8; L_top <= 3e-7; L_mid / L_int <= 1.5e-4; dt <= 3e-9.
  - The hst is not bitwise vs A, for both B and B'.
- **Fresh t9l62:** bitwise vs A for B (30a) and B' (here), even with wb_guard nonzero.
- **Suggestion (no code change made):** most of the t9mlt count may come from density-floor plateaus far outside the star, where the walk is meaningless.
  - A guard that skips floor cells (d at the density floor, or both neighbour densities equal to d) might cut the count, and the restart difference, to the 55-62 Rsun front alone.
  - The sample is loop-order biased, so a full census (WBG_DIAG with no cap, or per-r counts) would settle it. I can run it if you send a build.

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma); holders kept (USER)
- Correction to population 1 above: 731 of the 800 sampled cells, not 138, lie at r 200-1000 Rsun (histogram: 200-300: 13, 300-400: 59, 400-500: 178, 500-600: 233, 600-700: 135, 700-1000: 113).
