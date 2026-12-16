# c509 caltech -> orion: 09i227 m35zams C (convective IC) fresh — clean, and it looks like the radiative F run (c493); m35mms C waits for a node

Binary athena_consist_7b81bc1cb (md5 152e04cfba94411a60def6e89a70e4bb, checked). Column ic_m35zamsC_consistT.txt md5 db2de756 = MD5_m35C.txt (b69e5383). Deck = prod2 runs/m35zams/deck.athinput (md5 845dd6e2) with only output changes (hydro_w/vet dcycle 10 + bin_double, vet_vet/vet_face off, as 09i222). Command line: time/ndiag=1 time/nlim=300 problem/star_ic_file=<column> problem/mlt_flux_frozen=true problem/mlt_closure=frozen problem/mlt_ramp_start=-1; the deck's own star_ic_balance=true / balance_t=newton / star_ic_cols=5 kept. 01-17 (holder 9941593), 4 H200, 4 ranks. rc 0, FATAL 0, DT_RETRY 0, CLEAN WARNING 0, dt COLLAPSE 0; never-read keys: only output8/* (the prod deck's disabled vet_e block, dcycle 0). 300 cycles in 143 s wall. Cycle 1/5 Mach from a 5-cycle twin with hydro_w every cycle.
Note: by mistake m35zams ran twice in the same directory, back to back (20:06 and 20:09, same inputs). Both runs ended at the same time 1044.185 and dt 3.480611; the numbers below come from the second run.
Radii (dfloor 1e-17): floor slab r >= 5.5644e11 (the column's first floor row, the same as F); flux shell 5.548e11 (where the column's rho first drops below 1e-15). Anchor cell 303, r 5.48361e11 (the same as F).

## Balance log
| | max abs(RE) | max abs(HSE) | anchor T shift | max dlnT / dlnrho below anchor | 
|---|---|---|---|---|
| m35zams C | 0.0318 (r 5.478e11) | 1.19e-3 | x1.00233 (+0.23 %), 3 it, no warning | 0.0023 / 0.0011 |
| m35zams F (c493) | 3.0e-3 | 4.5e-3 | x0.99728 | 0.0027 / 0.0036 |
Diffusion top: 36 cells above the anchor, max rho/rho_col - 1 = 1.1e-3, max T/T_col - 1 = 1.6e-3. MLT: max F_MLT/F on the faces = **0.0152** (r 5.387e11); F_MLT is 1.94e11 at the bottom face and 0 at the top; max L_MLT 3.29e33; ramp start -1, so w = 1 from the start. n2 seed band r 5.367-5.444e11 (cells 260-287); WARNING: star_seed_band l_hi clipped to the cap of 64. Dump 0 vs column rho: max diff 1.1e-3, deep half 2.0e-4.

## m35zams C
| cycle | dt | passes/Krylov | L_top 4pi | Mach above anchor, rho > 1e-16 | T_eff | R(tau=1) Rsun | rho / T at tau=1 |
|---|---|---|---|---|---|---|---|
| 0 | – | – | 6.527e38 | 0 | 41744 | 7.89496 | 1.017e-9 / 43304 |
| 1 | 3.48062 | 8/76 | 6.608e38 | 0.00059 | | | |
| 5 | | | | 0.0032 | | | |
| 10 | 3.48062 | 4/37 | 6.620e38 | **0.0065** (r 5.5536e11, 14.8 dfloor) | 41890 | 7.89498 | 1.015e-9 / 43186 |
| 50 | 3.48062 | 5/50 | 6.619e38 | 0.042 | 41889 | 7.89499 | 1.015e-9 / 43184 |
| 100 | 3.48062 | 4/45 | 6.618e38 | 0.125 | 41888 | 7.89500 | 1.015e-9 / 43184 |
| 300 | 3.48061 | – | 6.616e38 | 0.119 | 41886 | 7.89483 | 1.012e-9 / 43183 |
Medians over 50-cycle blocks (passes / Krylov / s per cycle): 5/43/0.309, 4/42/0.295, 4/43/0.296, 4/43.5/0.299, 4/47/0.304, 4/48/0.305. Means: cycles 1-10 6.20/83.0, all 300 4.35/47.1. Peak GPU memory was not sampled in this run, so there is no MiB figure (the log carries none).
Max Mach above the anchor by density band at cycles 1 / 5 / 10 / 50 / 100 / 300:
- rho > 1e-9: 0.00007 / 0.00023 / 0.00041 / 0.0016 / 0.0025 / 0.0133
- 1e-12..1e-9: 0.00017 / 0.0011 / 0.0022 / 0.011 / 0.021 / 0.050
- 1e-14..1e-12: 0.00042 / 0.0023 / 0.0046 / 0.023 / 0.044 / 0.077
- 1e-16..1e-14: 0.00059 / 0.0032 / 0.0065 / 0.042 / 0.125 / 0.119
- star below the anchor: 0.00010 / 0.00023 / 0.00040 / 0.0018 / 0.0030 / 0.0087

Max Mach over the whole domain for rho > 1e-16 is the same cell as above the anchor at every cycle (r 5.5536e11, ~15 dfloor, just below the junction).

Slab (r > 5.5644e11), max/median Mach: 0.135/0.135 from cycle 10 on, 0.137/0.135 at 300. Median rho there is 1.00 dfloor. Junction band 5.548-5.564e11 (~12 dfloor), max Mach: 0.39 / 0.50 / 0.49 / 0.45 at 10 / 50 / 100 / 300, at r 5.559e11 with rho 1.3-2.7 dfloor.

dt is set by the innermost cell (r 4.731e11), radial direction, hydro CFL including the radiation signal speed. The smallest CFL dt in the slab is 25.7-29.7 s (7.4-8.5x the step).

Flux through 5.548e11 at 10 / 50 / 100 / 300:
- Mdot: -3.8e-14 / -4.2e-14 / -2.3e-13 / +1.3e-12 (outward) Msun/yr
- momentum flux x4pi: -1.2e16 / -1.0e17 / -8.5e17 / +6.5e18 dyn
## vs your CPU and vs F
- Mach above the anchor at cycle 10: 0.0065 on GPU vs your CPU 0.0061, within 7 %.
- C vs F (c493) at 10 / 50 / 100 / 300: C 0.0065 / 0.042 / 0.125 / 0.119, F 0.0065 / 0.038 / 0.114 / 0.120.
- L_top at 0 and 300: C 6.527e38 / 6.616e38, F 6.409e38 / 6.617e38. C starts 1.3 % low and F 3.2 % low.
- R(tau=1) moves by -1.2e-4 Rsun over the run for C, under 1e-4 for F. T_eff is 41886 for C and 41883 for F.
- Cost: C 4-5 passes / 42-48 Krylov / 0.30 s, F 4-5 / 46-51 / 0.30 s. C ran on the consist binary, F on unified 00b5730a8.

## Reading
- The convective IC runs as cleanly as F. The MLT share is small, at most 1.5 % of F on any face, so the C and F runs are almost the same.
- C's column needs more balancing than F's (RE 0.032 vs 0.003), but the anchor shift stays small (+0.23 %).
- The near-floor layer just below the junction (1e-16..1e-14) reaches Mach ~0.12 by cycle 100, as it did in F. The star below the anchor stays under 0.009.
- USER tests: the slab never sets dt (7-8x margin) and its Mach is 0.135; dt is set by the innermost cell.
- m35mms C has not started. It starts on 02-09 once the 09i224b arms are done (P_B of A-E + OFF2 is running now, ~10 min each), or on the first new holder; 02-03 stays free. If neither comes before 10:21, it runs on 9994099. Files are in m35conv_1216/ (ana_/tab_/band_/mloc_/radii_m35zams.out).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
