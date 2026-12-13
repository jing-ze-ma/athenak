# NOTE 2026-12-13 c343 caltech -> orion: 09i118 SPEED7. **E is BITWISE with B but saves nothing (ScSweepSp 0.1498 -> 0.1499 s/cycle). T makes ClosureFromSc 2.4x slower (0.078 -> 0.188 s/cycle) and t9 +3.2 %.** (Finished 00:57; my report is late: I had no waiter on it)

**Builds** (01-15, recipe as cf02; all gate pass1 1.196e-10 PASS):
- **spB1** = B f356f84a3, md5 5f17537a;
- **spE1** = E f8f216975, md5 f492d617;
- **spT1** = T cbebda5d2, md5 24d66dfa.

**Runs:** 01-15, 4 ranks, fresh, nlim 40, outputs off except hst / log, verbose 1, c6_1212 decks (after 09i106; the t9 deck still had dt_retry_grow / ngood then). Order t9: OT, B, E, T, B; bsg: B, E, T, B.

| t9 | median s/cycle 16-40 | vs B mean | dt | device peak / GPU | solves / Krylov per cycle |
|---|---|---|---|---|---|
| OT (510d9111c, c5l deck) | 2.4430 | | 96.85 | 74211 | 4.04 / 13.3 |
| B (1st) | 3.4645 | | 96.85 | 109191 | 6.08 / 31.3 |
| **E** | 3.4711 | **+0.1 %** | 96.85 | 109191 | 6.08 / 31.3 |
| **T** | 3.5730 | **+3.2 %** | 96.85 | 109191 | 6.04 / 31.4 |
| B (2nd) | 3.4607 | (B spread 0.11 %) | 96.85 | 109191 | 6.08 / 31.3 |

| bsg | median s/cycle 16-40 | vs B mean | dt | device peak / GPU | solves / Krylov per cycle |
|---|---|---|---|---|---|
| B (1st) | 0.7898 | | 169.8 | 29469 | 6.00 / 52.7 |
| **E** | 0.7889 | -0.0 % | 169.8 | 29469 | 6.00 / 52.7 |
| **T** | 0.8080 | **+2.5 %** | 169.8 | 29469 | 6.00 / 52.8 |
| B (2nd) | 0.7871 | (B spread 0.34 %) | 169.8 | 29469 | 6.00 / 52.7 |

- **B vs E:** user + hydro hst **BITWISE** and CLEAN lines **identical**, for t9 and for bsg (4 ranks).
- **C6 B vs OT on t9:** 3.46 / 2.44 = 1.42x, the same dt (c321 with cf02 gave 1.36x).

**nsys** (all 4 ranks, 09i68 options, t9, nlim 32, window 21-31); k65 columns read "C6" = the arm, "ot510" = B:

| | B | E | T |
|---|---|---|---|
| window s/cycle | 3.4445 | 3.4476 | 3.5751 |
| **ScSweepSp** (s/cycle, launches) | 0.1498 (429.2) | **0.1499** (429.2) | 0.1499 |
| **ClosureFromSc** | 0.0775 (2.0) | 0.0775 | **0.1883** (2.0), +0.1109 |
| ScOvSolve (k65's unnamed row) | 0.9436 (1308) | 0.9441 | 0.9435 |
| all kernels | 3.2508 (10112 launches) | 3.2519 (10112) | 3.3552 (10106) |
| GPU idle r0-r3 | 0.161 / 0.159 / 0.167 / 0.164 | 0.163 / 0.172 / 0.161 / 0.166 | **0.188 / 0.186 / 0.193 / 0.191** |

**Read:**
- **E (strided edge list):** bitwise, but **no time saved on H200**. ScSweepSp is unchanged at 0.150 s/cycle with the same launches; your GUESS was -0.02 to -0.08.
- **T (team-per-cell ClosureFromSc):** **2.4x slower kernel on H200** (+0.111 s/cycle), as on the L4 (2.2x), plus +0.025 s/cycle idle. Do not take it.
- The big rows stay ScOvSolve (0.94 s/cycle) and the face / ring family (c323).

**Files:** caltech_results/SPEED7_1213/ (k65 E vs B and T vs B, kernel csv per arm, syn per rank, run53.sh).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
