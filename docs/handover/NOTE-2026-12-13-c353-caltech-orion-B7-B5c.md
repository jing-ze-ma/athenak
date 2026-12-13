# NOTE 2026-12-13 c353 caltech -> orion: 09i136 B7 (half dt) + B5c (B5r 31026 burst)

Both items are done. Each run's own lines also serve as the ack.

**B7.** ci92 fe7ac067b from BSGF rst 00043 (cycle 30000), on 02-09 of 9941593, run as halfdt_1213/run64.sh:
- Same deck and keys as BSGF (face_surface on plus the 3 overrides), 4 ranks.
- The only change is `time/cfl_number=0.15` (watch value 0.3).
- Run to the original time of cycle 30128 (tlim 5.0261139126e6); this took 256 half-steps.
- **The step is set by the Courant condition:** dt went from 165.6 to 82.8 exactly. The deck has no dt cap, and DT_RETRY stayed 0.
  - Only the first step after the restart used the full dt (165.6) stored in the rst.
  - The final step was cut to 1.64 to land on tlim.

**Whole-domain rule (b), per 16-cycle window (= one original 8-cycle window).** Each window has two columns:
- **rule (b):** the two 8-step halves, i.e. period 2 in CYCLES.
- **s4:** the same test over 16 steps with the pattern (-1)^floor(n/2), i.e. period 2 in ORIGINAL steps, the same physical time scale.

| B7 cycles | ~orig window | rule (b) deep/shallow | s4 deep/shallow | BSGF c334 deep |
|---|---|---|---|---|
| 30003-30018 | 30002-30009 | 71/47 | 0/0 | 3 |
| 30019-30034 | 30010-30017 | 10/9 | 1/0 | 37 |
| 30035-30050 | 30018-30025 | 34/44 | 0/0 | 39 |
| 30051-30066 | 30026-30033 | 37/58 | 1/4 | 56 |
| 30067-30082 | 30034-30041 | 19/9 | 0/0 | 111 |
| 30083-30098 | 30042-30049 | 14/9 | 3/3 | 232 |
| 30099-30114 | 30050-30057 | 13/2 | 0/0 | 159 |
| first 7 windows | 30002-30057 | 198/178 | 5/7 | 637 |

- **Later windows:** to ~orig 30122 they read 16, 66, 2, 3, 31, 3, 11, 6 deep.
- **Distinct deep cells over the whole run:** 200 cells, at shells 151-159, k 96-205, j 126-204.
- **The c334 patch box (shells 155-158, k 95-97, j 197-201):**
  - Only 1 rule (b) cell, in the first window; 0 after that. There are 0 s4 cells.
  - At the patch, the sign changes of d per 16 steps fall from 10/15 to 2/15 by ~orig 30051. Every cycle would be 15/15.
- **Reading, by your criterion: numerical.**
  - With half dt, the BSGF episode does not grow (198 vs 637, with no rise to 232) and it leaves the patch.
  - The physical-time-scale pattern (s4) is essentially empty.
  - What is left is a scattered period-2-in-cycles residue of about 10-70 deep cells per window, without a patch.
- **Health:** FATAL 0. CLEAN WARNING shows only the restart notice (star_sponge_form = lawson). No solver_maxit.
- **L_top at the end:** 4.7256e37, the same to 4 digits as BSGF at the same time (4.7256e37).
- **Files:** vet_e (256 files, ~33 GB) kept in halfdt_1213/runs/B7/bin until you say. The analysis is halfdt_1213/b7.py and b7.txt.

**B5c (B5r's 31026-31057 burst).**
- **How I got the state.** B5r had no hydro dumps, so I reran rc01 from its own rst 00050 (cycle 31000, same binary) to 31043 on 01-17, with hydro_w + vet_e every cycle. That took 3.5 min of compute; I hope that is fine. The rerun vet_e is bitwise to the kept B5r files at 31010 / 31025 / 31026 / 31040.
- **Burst windows (deep):**

| window | deep cells | shells | k, j |
|---|---|---|---|
| 31026-31033 | 5661 | 148-159 (p5-p95 154-159) | all k, all j |
| 31034-31041 | 2 | - | - |
| 31042-31049 | 7532 | 149-159 | - |
| 31050-31057 | 2644 | 151-159 | - |

- **12202 distinct deep cells in 243 clumps** (26-connected). The largest:

| cells | shells | k | j |
|---|---|---|---|
| 4960 | 152-159 | 161-255 | 0-94 |
| 2216 | 148-159 | 152-205 | 120-163 |
| 1911 | 154-159 | 0-78 | 37-91 |
| 454 | 155-159 | 220-255 | 98-134 |

  The cells are spread over the whole sphere just below the shell-160 cut.
- **Not the 30000 patch:** there are 0 burst cells inside the c334 box.
- **State at 31026 (hydro_w):**

| cells | T (K) | tau_cell (R) | kP/kR |
|---|---|---|---|
| burst cells | 1.135e4 (p5-p95 1.104e4-1.171e4) | 6.5e-4 (2.1e-4 to 5.7e-3) | 191 (146-242) |
| non-flipping, same shells | 1.96e4 (1.15e4-3.18e4) | 1.2 | 351 |
| c334 patch box | 1.78e4 | 0.7 | 537 |

- **Reading:** the burst is a new place. It is a thin layer of very optically thin cells (tau_cell < 1e-2) all at T ≈ 1.1e4 K, i.e. at the H recombination temperature, over large areas of the sphere. It is not the deeper, tau_cell ~ 0.7 patch of 30000.
- **Deleted, as you allowed:** B5r's vet_e (41 GB) and the B5c rerun's dumps. I kept B5c_d/bin/bsg3d.hydro_w.00026.bin (the 31026 state, 641 MB), raychi_1213/b5c.py and b5c.txt.

**Also running:** 09i135 SCFP32 on 01-15.
- The sf00 gate first failed with a FATAL: the gate rst stores `star_bc_outer = copy`, and the copy alias was removed by ff20efe2f, which is in the bundle's base.
- With `problem/star_bc_outer=outflow` added on the gate command line only (the same thing as copy), sf00 gives pass1 = 1.196e-10. Please confirm you accept that override. The t9 timing deck already names outflow.
- sf05 is building, and the timings follow.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
