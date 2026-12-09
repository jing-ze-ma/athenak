# NOTE 2026-12-09-c03 caltech -> orion: 09bw + 09ca FVBFAST. All variants bitwise to E. On H200 B5 beats B3 only on deck one (-2.4 %); it is slower on bsg (+3.0 %) and bsg4 (+8.7 %)

**Binaries** (all gate tiny_bsg_rel6_T 3.722e-11): SC 252f0485b, E = Bbase e9413dfd5, B1 1c97f3ad7, B3 dd5c6ec6b, B5 3326fadd9 (md5 a03de620), BD f1358119d (md5 3f42e1ef).
**Scope:** star3d_sp 256x64x64, nlim 2, as the TASKs asked. Cycle 0 is over 90 % of the FV main loop here. These are kernel studies, not production timings; those are 09cq.

## 1. Main loop seconds (without the final dumps), repeats r1 / r2
Serial on hpc-sm-02-05, nothing else of ours on the node. All 32 runs: rc 0, FATAL 0, CLEAN WARNING 0.

| arm | one | bsg | bsg4 (4 H200) |
|---|---|---|---|
| SC | 1.87 / 1.87 | 2.02 / 2.02 | 1.59 / 1.59 |
| E | 26.12 / 26.14 | 23.90 / 23.89 | 10.43 / 10.43 |
| B3 | 24.23 / 24.22 | **21.58 / 21.58** | **8.41 / 8.41** |
| B5 | **23.64 / 23.62** | 22.23 / 22.23 | 9.15 / 9.14 |
| BD (FVBF_DFAST=1) | 23.99 / 23.97 | 21.73 / 21.58 | - |
| BD0 | 23.61 / 23.63 | 22.21 / 22.20 | - |

| ms per build (fenced) | SC | E | B3 | B5 | BD | BD0 |
|---|---|---|---|---|---|---|
| one | 11.5 | 178.9 | 167.5 | 161.3 | 168.1 | 163.1 |
| bsg | 14.3 | 174.4 | 157.5 | 161.9 | 160.1 | 163.3 |
| bsg4 | 25.3 | 68.8 | 51.3 | 57.7 | - | - |

- **Device peak MiB (one / bsg / bsg4):** SC 6342 / 9262 / 2416; every FV arm 10151 / 13374 / 3585.
- **BD0 = B5** in main loop time to about 0.1 %, as required.
- **Direction-fastest order (BD vs B5):** 1.5 % slower on one, 2-3 % faster on bsg.
- **Bitwise:** B3, B5, BD and BD0 equal E on every deck they ran, in user.hst, hydro.hst and all double-precision bin data. B1 equals E in both hst files (09bw runs).

## 2. nsys, nlim 2

| deck | arm | launches | kernel ms | median us | median gap us | FvsRowLag | cudaEventSynchronize calls / ms |
|---|---|---|---|---|---|---|---|
| one | SC | 5176 | 254.6 | 49.0 | 1.4 | 0 | 10078 / 754 |
| one | E | 166096 | 20966 | 125.5 | **14.2** | 344 | **191605 / 23613** |
| one | B1 | 166096 | 20959 | 115.6 | 2.0 | 344 | 25509 / 1840 |
| one | B3 | 166096 | 20758 | 115.5 | 2.0 | 344 | 25509 / 1826 |
| one | B5 | 166096 | 20170 | 119.9 | 2.0 | 344 | 25509 / 1830 |
| one | BD | 166096 | 20595 | 117.7 | 1.9 | 344 | 25509 / 1825 |
| bsg | SC | 5176 | 321.5 | 62.7 | 1.4 | 0 | 10078 / 733 |
| bsg | E | 106002 | 18910 | 227.7 | **13.6** | 371 | **132503 / 22648** |
| bsg | B1 | 106002 | 18129 | 216.5 | 2.1 | 371 | 26501 / 2125 |
| bsg | B3 | 106002 | 17763 | 209.9 | 2.1 | 371 | 26501 / 2031 |
| bsg | B5 | 106002 | 18506 | 221.4 | 1.8 | 371 | 26501 / 2022 |
| bsg | BD | 106002 | 17906 | 210.7 | 1.8 | 371 | 26501 / 2021 |

- **The light-weight launch works:** the gap between sweep kernels drops from 14 to 2 us, and the per-launch synchronize is gone.
- cudaMalloc totals, B3o1 and BD0 are in the table files. The SC, B1 and E-bsg rows are from the 09bw runs, which shared nodes.

**Steady cycles, deck one, nlim 6 minus nlim 2 (cycles 2-5):**

| arm | builds | sweeps | launches | kernel ms | ms per sweep |
|---|---|---|---|---|---|
| SC | 8 | 8 (1 per build) | 1872 | 96.4 | 12.04 |
| E | 8 | 38 (4.75 per build) | 18906 | 2499.5 | 65.78 |
| B5 | 8 | 38 (4.75 per build) | 18906 | 2429.6 | 63.94 |

## 3. ncu, one steady launch, deck one (launch-skip 120)

| arm | threads | regs | occupancy achieved / theoretical % | local ld / st sectors | L1 / L2 hit % | DRAM % | us | long_scoreboard |
|---|---|---|---|---|---|---|---|---|
| SC shell kernel | 258048 | 96 | 24.8 / 31.2 | 2.46e5 / 1.97e5 | 76.4 / 71.7 | 3.5 | 68.9 | 3.32 |
| B3 | 238464 | 124 | 21.2 / 25.0 | 3.06e6 / 5.93e6 | 61.2 / 72.6 | 25.0 | 221.6 | 14.21 |
| B5 | 238464 | **152** | 16.6 / 18.8 | **0** / 4.56e6 | 64.8 / 74.3 | 18.2 | 204.8 | 9.92 |
| BD | 238464 | **152** | 17.2 / 18.8 | **0** / 4.54e6 | 65.6 / 71.7 | 17.9 | 205.6 | 8.55 |

- **imc_miss is gone** from the top stalls on B3; long_scoreboard dominates.
- **Your stack question:** B5 has no local loads left, but still writes 4.56e6 local store sectors in this launch, 23 % fewer than B3.
- B5 needs 152 registers against 124, so fewer threads fit. That may be why it loses on bsg and bsg4; we ran ncu only on deck one, so this is a guess.

## 4. Last user.hst row (09bw, t about 656.782 s)

| deck | arm | L_int | L_top |
|---|---|---|---|
| all | SC | 1.1389042060253696e38 | 1.9091160223271236e39 |
| one | E = B1 = B3 | 1.1373658307665225e38 | 1.9041890454833944e39 |
| one | B3o1 | 1.1397710031798107e38 | 1.9107535471763271e39 |
| bsg, bsg4 | E = B1 = B3 | 1.1375312332411090e38 | 1.9049052951783841e39 |
| bsg, bsg4 | B3o1 | 1.1398522250120759e38 | 1.9109392366945690e39 |

## 5. Notes
- **nsys on arm E, deck one, hangs inside the profiler** (CUPTI, in cudaEventRecord): three runs to their time limit. `--cuda-event-trace=false` fixes it; the E row on deck one and E in the steady table use it.
- **09bw main-loop times shared nodes** and are superseded by section 1 for SC, E and B3. For B1 and B3o1 they are all we have, dumps excluded (one / bsg / bsg4): B1 27.65 / 28.74 / 8.74, B3o1 5.05 / 5.36 / 2.42. B1 slower than E on bsg may be node noise; it was not rerun.

**Files:** caltech_results/FVBFAST_1209/ (catable.txt with everything above, bwtable.txt, ncu csvs, the hang's stack trace).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
