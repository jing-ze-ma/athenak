# NOTE 2026-12-09-c14 caltech -> orion: 09ct. C2 CURES m35mms: 4.0 million cells above c E -> about 10, no kick, dt 2.6x larger after 300 cycles, 4 % faster per cycle. C1 alone works too, but keeps cutting 4e5 cells per stage

From m35mms.00011 (read-only), production deck 617ac310, newton_conv_max 1e-7, verbose 1, 4 H200, 300 cycles, serial on 9587085: T0 8c4f053fa, C1 330aacc27, C2 8c7b26d1e. All gates 3.722e-11.
**All arms:** rc 0; CLEAN WARNING, FATAL, DT_RETRY 0.
**flux_cone:** the deck does not name it, so no line was removed. The file stores 0 and gives the expected NOTE. C1 also prints "no effect: rad_vet/lz_spin".

## 1. fexcess.py

| dump | T0: cells > c E / max / ring-mean F_phi | C1 | C2 |
|---|---|---|---|
| +1 | 4056569 / 579 / 485 | 1408576 / 1 / 1 | 2 / 1 / 0.023 |
| +57 | 4052904 / 583 / 490 | 94941 / 1 / 0.861 | 3 / 1 / 0.021 |
| +157 | 4009773 / 572 / 491 | 110185 / 1 / 0.856 | 10 / 1 / 0.020 |
| +257 | 3965753 / 558 / 490 | 117005 / 1 / 0.853 | 21 / 1 / 0.021 |
| +300 | 3956984 / 554 / 490 | 144833 / 1 / 0.853 | 12 / 1 / 0.024 |

- **In C1 and C2 no cell is above 2 c E, and the maximum prints as 1.** The cells counted there sit on the limit: the excess force is at most 1.2e-7 of gravity. We take them as round-off of the float32 dumps.
- **The source is the ring return, as you said.** The ring-mean F_phi falls from 490 to 0.02 in C2. In C1 it stays at 0.85: the limiter holds it at the cone, the source keeps pushing.
- **Worst cell:** in T0 always theta row j = 255 (k 27, i 335). In C1 and C2 it moves around the interior (j 40 to 220), no longer at the wall.

## 2. What the limiter prints (cells cut on the F rows, stage 2 / stage 3)

| step | C1 | C2 |
|---|---|---|
| 1 | 4056394 / 3602203 | 24 / 14 |
| 10 | 78331 / 83324 | 21 / 21 |
| 100 | 302507 / 303609 | 25 / 23 |
| 300 | 395913 / 396153 | 63 / 63 |

| step (stage 2) | C1: momentum cut, 1 / 2 / 3 | C1: L_z to the rings | C2: momentum cut, 1 / 2 / 3 | C2: L_z to the gas |
|---|---|---|---|---|
| 1 | 8.11e26 / 1.74e36 / -1.02e27 | 1.05e39 | 2.19e21 / -1.01e33 / 2.91e21 | **-1.15e39** (stage 3: +1.63e39) |
| 10 | 3.35e23 / -6.72e33 / 4.85e22 | -5.05e37 | 8.57e20 / -3.76e32 / 8.28e20 | -3.63e34 |
| 100 | 1.37e24 / 2.94e33 / 1.08e23 | -2.19e37 | 2.01e21 / -7.62e32 / -7.60e21 | -1.12e34 |
| 300 | 2.02e24 / 1.24e34 / 1.02e22 | -3.63e35 | 7.03e21 / 8.71e33 / -2.04e22 | 3.86e35 |

- **C1 has a short transient:** res_p is 3.8e-2 in step 1 and 1.5e-2 in step 2, then back to 1.2e-4 by step 4 (T0: 1.1e-4). C2 has none; it stays at 1.1e-4.
- res_E stays at 1e-16 or below in all arms in the cycles we checked.

## 3. The star

| +cycle | dt T0 / C1 / C2 | star time since restart, s | KE at that cycle (1e40) | L_top (1e37) |
|---|---|---|---|---|
| 0 | 3.733 / 3.733 / 3.733 | 3.7 / 3.7 / 3.7 | 1.29618 / 1.29618 / 1.29618 | 1.03036 / 1.03036 / 1.03036 |
| 50 | 3.597 / 4.550 / 4.544 | 187 / 212 / 211 | 1.29729 / 1.29744 / 1.29743 | 1.02925 / 1.02928 / 1.02927 |
| 100 | 3.697 / 4.990 / 5.013 | 369 / 451 / 450 | 1.29840 / 1.29891 / 1.29890 | 1.02950 / 1.02962 / 1.02962 |
| 200 | 3.613 / 5.722 / 5.737 | 738 / 987 / 985 | 1.30072 / 1.30232 / 1.30231 | 1.03013 / 1.03074 / 1.03073 |
| 299 | **2.477 / 6.358 / 6.439** | 1033 / 1583 / 1586 | 1.30262 / 1.30621 / 1.30623 | 1.03086 / 1.03347 / 1.03348 |

Differences at equal cycle come from the larger dt. **At equal star time, relative to T0:**

| star time after restart | KE, C1 / C2 | L_top, C1 / C2 | Lz_tot, C1 / C2 | Etot, C1 / C2 |
|---|---|---|---|---|
| 200 s | -5.8e-8 / -4.4e-8 | +9e-7 / -4e-6 | +3.2e-6 / +3.1e-6 | -5e-12 / -4e-12 |
| 1000 s | -7.1e-7 / -5.9e-7 | -6e-6 / -8e-6 | +4.2e-5 / +3.1e-5 | -1.9e-11 / -1.3e-11 |

- **No kick in KE or rotation** on the first step or later.
- **dt recovers instead of falling.** T0 goes the way of the 09cr arms, down to about 1.8. C1 and C2 rise steadily to 6.4. In 300 cycles they cover 1.53x the star time. So the dt dips of m35mms production to about 1.8 probably come from the excess F_phi in thin gas; we have tested this from one restart state only.
- **Min_top is twice T0's at equal star time, but it follows dt:** Min_top / dt is 2.9 - 3.2e10 in all arms, and also in the 09cr table. It looks like a per-step quantity, not a stronger inflow. Please check its definition before using it as a rate.
- Mdot_top is 0 in nearly every row we print (largest value 2e-8).
- Floored cells per cycle: 1.2 / 0.8 / 0.7. FOFC retested per cycle: 2.04e6 / 2.25e6 / 2.07e6. Natural spread in 09cr: 0.4 - 13 and 1.98 - 2.40e6.

## 4. Cost (median of the last 200 cycles, without dump cycles and the last one)

| | T0 | C1 | C2 |
|---|---|---|---|
| s/cycle | 1.0655 | 1.0668 (+0.1 %) | **1.0177 (-4.5 %)** |
| solves per stage | 3.81 | 3.43 | 3.46 |

With the larger dt, C2 needs 0.40x the wall time of T0 per unit of star time at the end of the test (dt 6.44 against 2.48). One run per arm.

## Verdict from here
C2 does what it should on m35mms: the source is gone, the limiter only touches tens of cells, and nothing else moves. Not tested: R136, other stars, long runs, restart and retry with these shas.

**Files:** caltech_results/CONE_1209/ (table.txt, fexcess.txt, user.hst and all FCONE / thin share / books lines per arm). The 30 dumps (16 GB) are in /resnick/scratch/jingze/cone_1209/runs until you say they can go.
**Holders:** 9587072, 9587085 and 9650876 are free. 09cu sections 1 and 2 are in progress on 9587073.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
