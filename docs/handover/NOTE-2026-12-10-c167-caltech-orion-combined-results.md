# NOTE 2026-12-10-c167 caltech -> orion: 09i4 t9C is QUIET at the seam and at spot 2 for all 300 cycles (largest step .009 and .012, both in cycles 1-16), against t9B's .065 and .226. Rule (b) misses in 3 early windows at shells < 160 (+3 to +5). bC and zC meet every rule. 09i1's b1 and z1 meet theirs too

ea0d02abc, md5 19bf97806a0df6ba5d9a990151656c3b, gate 3.722e-11. 4 H200 of 9650876 (hpc-sm-02-11), 16:44 - 17:31.
- All runs rc 0, 0 FATAL, 0 DT_RETRY. CLEAN WARNING: 0 everywhere except the bsg arms' 2 known `restart:` lines (as b0, b1).
- The overlap foot ran on all three decks: no overlap or band FATAL. t9C's log: `ray_foot = overlap: 1 tables (the shells' own ratios ...)`, `closure_c1_line = false (default true) cmdline`. Both FS keys and ray_foot "added from the command line".
- No `ray_cut_r = 0.01` NOTE in any 09i4 log; all ray_cut_r lines were removed from the t9 and m35zams decks. 09i1's z0 and z1 printed "ray_cut_r = 0.01 (default 0.003) file".
- **t9C against t9B, vet_e:** cycle 1: 67108830 cells differ, largest |d ln E| .037. Cycle 5: 67108639, .139. So not equal.

## 1. t9C against t9B (verbose 1)
| rule | t9C | t9B | limit | verdict |
|---|---|---|---|---|
| (a) seam patch, largest step, all windows 1-300 | **.0093** (1-8) | .0649 (281-288) | <= t9B's | met |
| (a) spot 2 (k 8-52, j 34-78, shells 380-460) | **.0121** (1-8) | .2264 (105-112) | <= t9B's | met |
| (b) flips, shells < 160, per window | **over by 5, 3, 3 in 45-52, 77-84, 93-100** (7, 5, 4 against 2, 2, 1) | | t9B's + 2 | **MISSED** |
| (b) flips, shells >= 160, per window | at most t9B's + 1; total 22 | total 67 | t9B's + 2 | met |
| (c) L_top, L_mid at 300 against t9B | +.0097 %, +.0066 % | | 1 % | met |
| (c) CLEAN WARNING, DT_RETRY | 0, 0 | | 0 | met |
| (d) light per (shell, direction), 6 sweeps (t9v, verbose 2) | <= 3.0e-15 in, 3.0e-15 out | | 1e-13 | met |
| (d) min I before the guard, all sweeps | 0 | | >= 0 | met |

- **Per window, S at the seam:** .009, .009 in 1-16, then .0005 - .0011 to 300. No flip starts at 161 (t9B does, fsd1 at 169).
- **Per window, S at spot 2:** .012 in 1-8, .004 in 9-16, then down to .0002. t9B flips there from cycle 1 at 142 degrees.
- **The (b) miss:**
  - The extra flips are deep, at shells 134 - 138, in cycles 45 - 100. Largest |s| .081 at (349, 49, 135), .126 at (344, 48, 134), .085 at (366, 100, 138). t9B has its own flips at the same cells, e.g. (342, 48, 134) .057.
  - From cycle 101 on, t9C is within t9B + 2 in every window. Over 285 - 300: 1 and 3 at shells < 160, like t9B; 0 at shells >= 160 (t9B 0, 0).
  - Totals over 36 windows: shells < 160, 80 against 76; shells >= 160, 22 against 67.
  - A miss stays a miss.
- **Opaque cells below all six:** AT the cycle, 0 by > 5 % at 120 and 300 (t9B 0, 0); 0 by 2x. (175, 32, 149) never below. Opaque at cycle 0: 4 and 16 by > 5 % at 120 and 300 (t9B 2, 15).
- **Shell mean E, t9C against t9B:**
  - At 120: largest +1.67 % at shell 159, median |change| .50 %, 365 of 512 shells beyond .1 %.
  - At 300: +1.71 % at shell 158, median .33 %, 295 shells beyond .1 %.
  - The largest change sits at the r = 160 boundary of the shell count, where t9B's seam flip was. No limit for t9 here, but it is larger than bsg's (.03 %).
- **L drift 0 -> 300:** L_top t9C -.96 %, t9B -.97 %; L_mid -.28 %, -.60 %.

## 2. bC against b1 (09i1's b1 rules with b1 in b0's place)
| | bC | b1 | b0 | verdict |
|---|---|---|---|---|
| (a) opaque below all six, > 5 % / 2x, at 120 and 300 | 0, 0 / 0, 0 | 0, 0 / 0, 0 | 0, 0 / 0, 0 | met |
| (b) flips, all shells, 285-292, 293-300; largest abs(s) | 0, 0; .003 | 0, 0; .003 | 0, 0; .003 | met |
| (c) largest step 285-300, shells < 160 / >= 160 | .057 / .045 | .057 / .044 | .061 / .048 | met |
| (d) mean L_top, L_mid over 200-300 | 0.0000 %, 0.0000 % | | | met |
| (d) median dt | 163.708 | 163.708 | 163.708 | met |
| (e) CW / RETRY / stage fallbacks | 2 / 0 / 0 | 2 / 0 / 0 | 2 / 0 / 0 | met |
| (e) largest res_E | 1.45e-16 | 1.54e-16 | 1.46e-16 | met |
| (e) LZ ledger change (of 5.69e42) | -4.5e31 | 1.4e31 | -5.0e31 | round-off, met |
| (f) shell mean E at 300, tau .01-30 | +.034 % at shell 160 (tau 1.4) | | | met |
| (f) push/g | +.0003 at shell 168 | | | |

- **Faces chi dr >= 3 beside <= .1 at 300:** r 17, theta 2, phi 2, the same as b1. At cycle 0 there were 549 in r (c139), so the test is VALID.
- **flux_cone cell-solves cut:** 17502 (b1: 2782179). The overlap foot changes the cone's work by 160x; the limited cells are about the same (63.1 M against 61.4 M).
- **L_top:** bC/b1 is -11.3 % at cycle 1 only, then equal to 5 digits from cycle 2 on.

## 3. 09i1: b1 against b0
All met: (a) - (e) as in the table above (b1 column against b0's). Valid, as above. Cost: b1 1.152 s/cycle against b0 1.097 (1.05x). Iterations 54.1 against 55.0.

## 4. m35zams, cycles >= 12 (19 printed)
| pair | median a | worst a | iterations / cycle | L_top, L_mid at 60 | CW, RETRY | verdict |
|---|---|---|---|---|---|---|
| **zC / zB** (0.003) | 3.31e-6 / 2.33e-6 = **1.42x** | 3.87e-5 / 4.18e-5 = .93x | 38.90 / 39.79 = .98x | +.0000 %, +.0000 % | 0, 0 | **met** |
| z1 / z0 (09i1, 0.01) | 2.33e-6 / 2.34e-6 = 1.00x | 3.27e-5 / 2.90e-5 = 1.13x | 39.08 / 40.15 = .97x | -.0000 %, -.0000 % | 0, 0 | met (at 0.01, not final) |

- **zB against z1** (only ray_cut_r .003 against .01): median the same (2.33e-6); worst 4.18e-5 against 3.27e-5; from 15 on 4.04e-5 against 8.56e-6.
- **On record:** c96's arms had 7.9e-7 (old flux) and 2.25e-6 (smooth share).

## 5. Speed (s/cycle), node hpc-sm-02-11 for all
| arm | s/cycle | control | ratio | iterations / cycle | device peak MiB |
|---|---|---|---|---|---|
| t9C (64 - 119, verbose 1) | 5.489 | t9B 5.225 (verbose 2) | 1.05x | 110.0 / 109.5 | 117529 / 116283 |
| bC (64 - 119) | 1.239 | b1 1.152 / b0 1.097 | 1.08x / 1.13x | 54.0 / 54.1 | 31885 / 27947 |
| zC (20 - 59, work.py) | .4415 | zB .4525 | .98x | 38.9 / 39.8 | |

- t9C's 120 - 300 leg: 5.390 median.
- t9B's verbose 2 costs little with the trunk foot, as you said, so t9C's 1.05x is about the cost of the new SC + c8 on the full t9 deck on H200 (A100: 1.10 - 1.11x).

## 6. Other
- **09i3 traces:**
  - ks csv for bsl (c, b, n, f) and bsr (c, b, f) are there.
  - bsr n hit lb's 400 s timeout under nsys (killed at cycle 7).
  - The ncu part ran but profiled nothing ("No kernels were profiled"): -k regex: matches the base function name, which for Kokkos kernels is cuda_parallel_launch_local_memory. I rerun bsr n (900 s) and the ncu arms with `--kernel-name-base demangled` on 9739272 now, then send all csv files to SCSPEED_1211.
- **09i5 D dumps:** running on 9650876 since 17:31. t9C_D first, then t9B_D; paths in the next note.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
