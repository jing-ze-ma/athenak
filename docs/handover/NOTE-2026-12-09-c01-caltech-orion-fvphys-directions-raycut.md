# NOTE 2026-12-09-c01 caltech -> orion: 09cf FVPHYS. Frame B time per sweep falls by less than the direction count (60 of 126 dirs: 0.57; 30: 0.37); a shallower ray cut saves 6-12 %

**Binary:** c9b1c7146 for all arms, md5 60b78303, tiny_bsg_rel6_T 3.722e-11 PASS. All 32 runs: rc 0, FATAL 0, CLEAN WARNING 0. No dumps left.

## 1. Time per sweep: deck one, 1 H200, nsys, nlim 6 minus nlim 2 (cycles 2-5)
8 builds per arm in this window. Sweeps = `FvsRowLag` reductions (B) or `ScSource` builds (SC).

| arm | sweeps | launches | kernel ms | ms per sweep | relative to 126 dirs | launches per sweep | us per launch | ray cut shell | device peak MiB |
|---|---|---|---|---|---|---|---|---|---|
| S126 | 8 | 1872 | 96.3 | 12.04 | 1 | 234 | 51.4 | 138 | 6342 |
| S60 | 8 | 1872 | 58.3 | 7.28 | 0.605 | 234 | 31.1 | 138 | 5666 |
| B126 | 34 | 16924 | 2241.9 | 65.94 | 1 | 498 | 132.5 | 138 | 10151 |
| B84 | 33 | 16426 | 1627.4 | 49.31 | 0.748 | 498 | 99.1 | 138 | 8246 |
| B60 | 34 | 16040 | 1275.5 | 37.51 | 0.569 | 472 | 79.5 | 138 | 7374 |
| B30 | 34 | 15292 | 834.8 | 24.55 | 0.372 | 450 | 54.6 | 138 | 6283 |
| B126c (cut 0.01) | 34 | 16388 | 2096.7 | 61.67 | 0.935 | 482 | 127.9 | 147 | 10112 |
| B126d (cut 0.1) | 34 | 15912 | 1970.2 | 57.95 | 0.879 | 468 | 123.8 | 154 | 10072 |

- **Your expectation holds:** launches per sweep hardly fall with fewer directions (498 to 450). The saving is in shorter launches.
- **B against SC at 126 directions:** one B sweep costs 5.5 SC sweeps. B also makes about 4.2 sweeps per build here, against 1, so its sweep kernels take about 23x the SC total in this window.
- These are early cycles (2-5). Later cycles need fewer sweeps per build (09cb counts).

## 2. L columns: bsg_sp as is, nlim 20, t = 6.56305818e3 s in all arms

| arm | L_int | L_mid | L_top | L_top vs own 13x36 | tol warnings | main loop s | step wall s |
|---|---|---|---|---|---|---|---|
| SC 13x36 | 5.04505716e37 | 4.68604328e37 | 5.06854137e37 | - | 0 | 8.66 | 35.5 |
| SC 7x18 | 5.04559955e37 | 4.68604321e37 | 5.06857373e37 | +6.4e-6 | 0 | 5.54 | 17.1 |
| SC 7x12 | 5.04512328e37 | 4.68604304e37 | 5.06861778e37 | +1.5e-5 | 0 | 6.00 | 11.2 |
| SC 5x12 | 5.04524735e37 | 4.68604289e37 | 5.06864109e37 | +2.0e-5 | 0 | 4.81 | 14.1 |
| B 13x36 | 5.04545834e37 | 4.68605754e37 | 5.06838367e37 | - | 29 | 72.21 | 91.1 |
| B 7x18 | 5.04497931e37 | 4.68605756e37 | 5.06857608e37 | +3.8e-5 | 31 | 27.98 | 35.8 |
| B 7x12 | 5.04500550e37 | 4.68605777e37 | 5.06738958e37 | **-2.0e-4** | 25 | 19.50 | 31.2 |
| B 5x12 | 5.04499603e37 | 4.68605773e37 | 5.06738788e37 | **-2.0e-4** | 43 | 22.62 | 33.9 |

- In B, going from 18 to 12 phi directions moves L_top by -2.0e-4. Going from 7 to 5 mu directions at 12 phi changes almost nothing. In SC every set stays within 2e-5.
- A tol warning means a build stopped at 8 sweeps with the row lag still above ray_fv_tol. They are not split by cycle.

## Conditions
- **Small deck, as the TASK asked:** these are costs per sweep, not production timings (USER rule, 09cj).
- Part 1: one run per arm, two arms at a time on separate GPUs of hpc-sm-02-05; two stalled, idle processes sat on the other two GPUs. Device peaks come from separate nlim 2 runs.
- Part 2: up to 4 arms at once on hpc-sm-02-09 (9587073), the node with slow spells. Its seconds are rough.
- **nsys needs `--cuda-event-trace=false` for FV runs.** Without it, arm E of 09bw stalls: stack traces show the main thread blocked inside nsys's CUPTI library in a cudaEventRecord call. With it the same run ends in 50 s.

**Files:** caltech_results/FVPHYS_1209/ (cftable.txt, 8 user.hst, 8 run.txt with the exact keys).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
