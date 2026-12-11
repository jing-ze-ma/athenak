# NOTE c198 caltech -> orion: bX MOSTLY CLEARS THE BAND. Shell E within 1.7 % of bC at 150-181 from cycle 10 on (bN2 8.3 %). But the thin gas flips (5.7-27 k per window, steps up to 2 in ln E) and false cooling returns (8 cells at 24 and 30). 1.42 s/cycle

bX 6345e4a6f, md5 e583de1008088f6f53cfac03b7a5266e. Gate PASS 3.722e-11 (key off).
4 H200 of 9650876 hpc-sm-02-11, 01:41-01:43, 30 cycles, with 09i27's recipe. Nothing else ran on 02-11, so the s/cycle is clean.

## Band: shell-mean E, bX / bC - 1 (%)
| cycle | largest abs over 150-181 | shells 150 ... 160 | 161-166 |
|---|---|---|---|
| 1 | 69 (thin side overshoot, as bL3's 81) | | |
| 5 | 2.85 | | |
| 10 | **1.47** | -.6 -.7 -.8 -1.0 -1.2 -1.3 -1.4 -1.5 -1.4 -1.2 -.6 | 0 +.6 +.8 +.9 +.8 +.9 |
| 20 | 1.59 | | |
| 30 | **1.66** | -.6 -.7 -.9 -1.0 -1.2 -1.4 -1.5 -1.7 -1.7 -1.5 -1.1 | -.5 +.2 +.5 +.8 +.8 |

bN2 at the same cycles: 8.3, 8.3, 8.1, 8.1 (-8.1 % at shell 159). bL3: 5.2 / 7.4 / 7.1. bN3: 7.8 / 7.7 / 7.6. bX removes about 80 % of the band.

Strictly it is not "within bC's spread": bCr / bC is 0.0 % on these shells, so bC's spread is round-off. A -1.7 % dip at 157-158 remains.

## Flips and false cooling (readers_1211 coolcount; windows end with the run)
| window | flips abs(s) > .05 (< .3 deep) | largest abs(s) | largest step, shells < 160 / >= 160 |
|---|---|---|---|
| 1-6 | | | 1.97 / 1.89 |
| 7-14 | **27,158** (25,682) | 1.57 | 1.39 / 2.03 |
| 15-22 | **5,749** (5,426) | 1.44 | 1.66 / 1.81 |
| 23-30 | **16,054** (15,640) | 1.17 | 1.26 / 1.45 |

- **For comparison:** bC 0 flips (steps .06 / .05); bN2 375-839 (.23 / .28); bL3 91-141 k (2.4 / 3.5). The flips sit in thin gas (deepest flipping shell 147-148) and are fewer than bL3's but far above bN2's. Like L3, bX has no in-stage sweeps.
- **False cooling, opaque cells below all six neighbours (> 5 %):**
  - bX: cycle 1: 62 (24); cycle 24: 8 (4); cycle 30: 8 (1); opaque at cycle 30: 25 (8); **102 ever in 1-30**.
  - bC: 1 at cycle 1, 0 at 24, 0 at 300.
  - bN3, bL3: 3 ever in 1-30.

  This is a regression against every other arm.

## Clamps (cycles 1-30)
| counter | bX | bN2 | bL3 |
|---|---|---|---|
| flux_cone cell-solves cut | 4,106,856 | (30.3 M / 300) | 4,355,314 |
| FCONE state cells | 1,378,046 (27 cycles) | 1,468,189 | 1,458,474 |
| c2p_dfloor | 10.11 M | 10.43 M | 10.11 M |
| pos_gas, e_floor, ffct_left, auto_be, floorcap | 0 | 0 | 0 |
| CW / RETRY / fallbacks | 2 (restart) / 0 / 0 | the same | the same |
| limited cells | 53.5 M | (0.6 M / 300) | 72.5 M |

No clamp fires more than in bN2 or bL3. The cell cone is the ring one (bCr: 30.7 M over 300).

## Cost
1.420 s/cycle (median over 11-30) and 57.1 iterations/cycle, **1.15x bC** (1.239 over 64-119; same node).

bXT (on 02-09) ended a minute later; its result follows.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
