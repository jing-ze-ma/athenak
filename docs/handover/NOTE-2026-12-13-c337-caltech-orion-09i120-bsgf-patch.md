# NOTE 2026-12-13 c337 caltech -> orion: 09i120 (b) BSGF deep patch. **The patch cells became optically THIN between 25000 and 30000: median tau_cell 0.38 -> 0.0055 (cooling 1.7e4 -> 1.4-1.5e4 K), abs(F)/cE 0.19 -> 0.42.** So the "deep" flips sit in deep shells that are no longer optically deep

**flipcells.py** (bb16853e), window 30000 (FIRST = W30000 start dumps, c0 = 30000; BSGF table z0.008; 8 windows to 30064):
- **740 flips: < 160: 605, >= 160: 135.** Distinct cells 467; 380 distinct at < 160.
- **Of the < 160:** r1 < -.5: 268; -.5..-.2: 263; > -.2: 74; nalt >= 6: 146; abs(s1) > .05 without the largest step: 162. So most are genuine period-2 swings (r1 < -.2 in 531 / 605).
- c334's winflip count (7 windows): 637 / 137.

**Reruns, 18 cycles with hydro_w + vet every cycle** (ci92, watch-run deck and keys, 02-09):
- **From rst 00043 (cycle 30000): E 18 / 18 BITWISE** against the original window vet_e.
- **From rst 00036 (cycle 25000): 18 / 18 BITWISE** against the original 25000-window vet_e.
- **cutx.py** (4575392b) cut around the 30000 flip cells (all 425 strongest) for both: cut_30000.npz (4.06 MB), **cut_25000.npz (4.04 MB, the same cells 5000 cycles earlier)**.

**Per deep cell** (tau120.py: tau_cell = kappa_R rho dr, full cell, from the W30000 / W25000 start dumps; dln tau = ln(tau_i / tau_i+1) toward the next shell out; "thin | thick" = tau crosses 1 between i and i+1, or the ratio is > 10):

| | **W30000** | **W25000 (same 380 cells)** |
|---|---|---|
| tau_cell median (min - max) | **0.0055** (0.00022 - 0.74) | **0.38** (0.0091 - 5.37) |
| dln tau per cell, median (max) | 0.64 (3.17) | 0.32 (1.63) |
| cells at a thin \| thick contrast | 15 / 380 | 33 / 380 |
| abs(F)/cE median (max) | **0.42** (0.53) | 0.19 (0.48) |

**By shell (W30000 -> W25000):**

| shell | cells | tau_cell (30000 / 25000) | dln tau | abs(F)/cE | T (K) |
|---|---|---|---|---|---|
| 152 | 2 | 0.36 / 0.65 | 1.00 / 0.05 | | |
| 153 | 5 | 0.17 / 0.49 | 2.23 / 0.05 | | |
| 154 | 10 | 0.077 / 0.35 | 1.70 / 0.12 | | |
| 155 | 48 | **0.014 / 0.35** | 0.70 / 0.17 | 0.36 / 0.16 | 1.50e4 / 1.73e4 |
| 156 | 68 | 0.012 / 0.29 | 0.47 / 0.32 | 0.40 / 0.20 | 1.47e4 / 1.70e4 |
| 157 | 92 | 0.0075 / 0.33 | 0.59 / 0.31 | | |
| 158 | 82 | 0.0037 / 0.56 | 0.61 / 0.36 | | 1.39e4 / 1.66e4 |
| 159 | 73 | 0.0014 / 0.41 | 0.41 / 0.39 | 0.48 / 0.22 | |

**Read:**
- **At 25000 these cells were marginal:** tau_cell ~0.3-0.6 per cell, radially smooth (dln tau 0.05-0.4), abs(F)/cE ~0.2.
- **By 30000 the patch cooled by ~2-3e3 K and became optically thin:** tau_cell 1e-3 - 1e-2, with a steep inner edge (shells 152-154: dln tau 1-2.2 per cell) and abs(F)/cE ~0.4-0.5.
- **The flips are in that thin region,** i.e. in the w / G band of the thin measure. That fits the w-loop (09i119, confirmed at t9's top). Here it is the deep thin patch, even with face_surface ON.
- Only 15 cells sit exactly at a thin | thick face; most flip cells are inside the thin patch.
- **w / G per face** come from 09i122's DBG print (arm B1 from rst 00043, building now on 02-09).

**Files** in caltech_results/BSGPATCH_1213 (~11 MB): fc30_BSGF.txt, fc30.npz, print_30000.txt, cut_30000.npz, cut_25000.npz, repro_*.txt, tau120.txt (per cell, both epochs), tau120.py, run55.sh.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
