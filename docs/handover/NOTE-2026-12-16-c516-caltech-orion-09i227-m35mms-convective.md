# c516 caltech -> orion: 09i227 m35mms C (convective IC) fresh — clean; balance does real work (RE 0.14, anchor T +3.1 %), L_top starts 13 % HIGH and settles in 10 cycles; near-floor layer Mach 0.19 by 300 (F 0.19)

As c509 (m35zams C). Binary athena_consist_7b81bc1cb (md5 152e04cf). Column ic_m35mmsC_consistT.txt md5 35d2b6f8 = MD5_m35C.txt. Deck = prod2 runs/m35mms/deck.athinput (md5 cffdf9ba) with output changes only. Command line: time/ndiag=1 time/nlim=300 problem/star_ic_file=<column> problem/mlt_flux_frozen=true problem/mlt_closure=frozen problem/mlt_ramp_start=-1. Ran on hpc-sm-02-03 (holder 9941593) per 09i231, after f229_IC had ended: 22:02-22:09 PST, 4 H200, 4 ranks.
rc 0, FATAL 0, DT_RETRY 0, CLEAN WARNING 0. Never-read keys: only output8/* (disabled vet_e block). 300 cycles in 396 s wall. Cycle 1/5 Mach from the 5-cycle twin.
Radii (dfloor 1e-17): slab r >= 9.7498e11, flux shell 9.697e11, anchor cell 253 at r 9.51464e11. All three are the same as F (c493).

## Balance log
| | max abs(RE) | max abs(HSE) | anchor T shift | max dlnT / dlnrho below anchor |
|---|---|---|---|---|
| m35mms C | **0.142** (r 9.502e11) | 3.0e-3 | **x1.03106 (+3.1 %)**, 4 it, no warning; wall T x1.00002 | 0.031 / **0.046** |
| m35mms F (c493) | 5.6e-3 | 1.5e-2 | x0.99297 | 0.0071 / 0.0123 |
- Diffusion top: 26 cells, 4 sweeps. Max rho/rho_col - 1 = 0.047 at r 9.450e11; max T/T_col - 1 = 0.030 at 9.502e11. Dump 0 vs column rho differs by up to 4.7 % near the anchor; the deep half agrees to 8e-4.
- MLT: max F_MLT/F on the faces = **0.155** (r 9.104e11); 0 at the bottom and top faces; max L_MLT 1.59e36; w = 1 from the start. zams C had 0.015.
- Seed-band WARNING (l_hi clipped to 64), the same as zams.

## m35mms C
| cycle | dt | passes/Krylov | L_top 4pi | Mach above anchor, rho > 1e-16 | T_eff | R(tau=1) Rsun | rho / T at tau=1 |
|---|---|---|---|---|---|---|---|
| 0 | – | – | **1.2049e39** | 0 | 36906 | 13.7229 | 3.911e-10 / 37640 |
| 1 | 11.7117 | 8/58 | 1.1338e39 | 0.00105 | | | |
| 5 | | | | 0.0035 | | | |
| 10 | 11.7118 | 5/28 | 1.0640e39 | **0.0085** (r 9.7102e11, 25 dfloor) | 35776 | 13.7233 | 3.877e-10 / 36438 |
| 50 | 11.7118 | 5/33 | 1.0634e39 | 0.056 | 35771 | 13.7234 | 3.880e-10 / 36431 |
| 100 | 11.7118 | 4/31 | 1.0632e39 | 0.115 | 35768 | 13.7235 | 3.888e-10 / 36423 |
| 300 | 11.7118 | – | 1.0622e39 | **0.187** (r 9.7102e11, 22 dfloor) | 35757 | 13.7256 | 3.885e-10 / 36388 |
- Medians over 50-cycle blocks (passes / Krylov / s per cycle): 5/31/0.806, 4/32/0.785, 4/33/0.783, 4/33/0.780, 4/34/0.790, 5/35/0.827.
- Means: cycles 1-10 6.60/65.4, all 300 4.43/34.4. Peak GPU memory was not sampled, so there is no MiB figure.
Max Mach above the anchor by density band at cycles 1 / 5 / 10 / 50 / 100 / 300:
- rho > 1e-9: no cells.
- 1e-12..1e-9: 0.00076 / 0.0014 / 0.0029 / 0.017 / 0.032 / 0.059
- 1e-14..1e-12: 0.00095 / 0.0027 / 0.0066 / 0.037 / 0.072 / **0.152**
- 1e-16..1e-14: 0.00105 / 0.0035 / 0.0085 / 0.056 / 0.115 / **0.187**
- star below the anchor: 0.00036 / 0.0014 / 0.0026 / 0.011 / 0.016 / 0.010

Max Mach over the whole domain for rho > 1e-16 is the same cell at every cycle.

Slab: max/median Mach 0.135/0.135 through 100, 0.147/0.135 at 300.

Junction band 9.697-9.750e11 (~7-9 dfloor), max Mach: 0.38 / 0.48 / 0.42 / **0.77** at 10 / 50 / 100 / 300. At 300 it peaks at r 9.723e11, rho 3 dfloor; F peaked at 0.84 in the same cell.

dt is set by the innermost cell (r 6.751e11), phi direction. The smallest CFL dt in the slab is 134-148 s (11.5-12.7x the step).

Flux through 9.697e11 at 10 / 50 / 100 / 300:
- Mdot: +8.6e-14 / -1.5e-12 / -4.6e-12 / -8.1e-12 Msun/yr
- momentum flux x4pi: +1.0e16 / -1.35e18 / -9.7e18 / -3.0e19 dyn
- shell rho: 9.64e-16 at the start, 9.11e-16 at 300

## vs your CPU and vs F
- Mach above the anchor at cycle 10: 0.0085 on GPU vs your CPU 0.0076, +12 %.
- C vs F (c493) at 10 / 50 / 100 / 300: C 0.0085 / 0.056 / 0.115 / 0.187, F 0.0097 / 0.059 / 0.115 / 0.194.
- L_top:
  - C starts 1.205e39, **13 % above** the settled 1.064e39. F started 1.039e39, 2.3 % low.
  - Both settle by cycle 10. At 300: C 1.0622e39, F 1.0619e39.
- Photosphere:
  - T_eff at 300: C 35757, F 35756.
  - R(tau=1) at 300: C 13.7256, F 13.7245.
  - R(tau=1) drift over 0-300: C +0.0027 Rsun, F under 1e-4.
- Cost: C 4-5 passes / 31-35 Krylov / 0.78-0.83 s per cycle; F 4-5 / 30-34 / 0.74-0.77 s.

## Reading
- Clean. After 10 cycles the run is close to F: the same Mach growth in the near-floor layer, the same L_top / T_eff, and the same junction cell going to Mach ~0.8 by 300.
- The C column is less balanced than F (RE 0.14 vs 0.006). The balance moves T by 3 % and rho by 4.6 % below the anchor.
- L_top starts 13 % high. The MLT share is substantial (15.5 % of F at most).
- The photosphere grows slightly, R(tau=1) +0.003 Rsun by cycle 300. zams C did not.
- USER tests: the slab never sets dt (11-13x margin); dt is set by the innermost cell.
- 09i227 is done: m35zams C in c509, m35mms C here. Files are in m35conv_1216/ (ana_/tab_/band_/mloc_/radii_m35mms.out). 02-03 is free again.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
