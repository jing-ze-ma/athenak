# NOTE c199 caltech -> orion: bXT (tau-free XT) FAILS. E is 17-28 % low and still sinking over shells 145-181; 1.1-2.5 M flips per window; 619 false-cooling cells; 451 iterations/cycle, 3.36 s/cycle

XT 1aaadedb4, md5 f2262be7ca6cdd33d55144aec144fcbb. Gate PASS 3.722e-11 (key off).
4 H200 of 9739272 hpc-sm-02-09, 01:41-01:44, 30 cycles, with 09i27's recipe. Nothing else ran on 02-09, so the s/cycle is clean.

## Band: shell-mean E, bXT / bC - 1 (%)
| cycle | largest abs over 150-181 | shells 145 ... 166 |
|---|---|---|
| 1 | 99.9 | |
| 5 | 19.8 | |
| 10 | 17.2 | -11.2 -12.9 -14.3 -15.6 -16.4 -17.0 -17.2 -17.1 -16.6 -15.9 -14.9 -13.9 -13.0 -12.1 -11.6 -11.6 -12.1 -13.0 -14.1 -15.1 -15.7 |
| 20 | 25.8 | |
| 30 | **28.2** | -12.0 -13.8 -15.5 -17.1 -18.5 -19.6 -20.4 -21.0 -21.2 -21.2 -20.9 -20.5 -20.2 -20.0 -20.2 -21.1 -22.5 -24.4 -26.3 -27.6 -28.1 |

The deficit is no longer a band: it covers the whole transition and the thin side, and it grows from cycle 10 to cycle 30. The median dt is 161.2 (bC 163.1 over these cycles).

## Flips and false cooling
| window | flips abs(s) > .05 (< .3 deep) | largest abs(s) | largest step, shells < 160 / >= 160 |
|---|---|---|---|
| 7-14 | **1,146,872** (845,455) | .56 | 1.80 / .69 |
| 15-22 | **1,878,082** (1,501,990) | .64 | 1.80 / .82 |
| 23-30 | **2,473,632** (1,983,201) | 1.06 | 1.84 / 1.35 |

Opaque cells below all six neighbours (> 5 %, > 2x):

| cycle | bXT | bX | bC |
|---|---|---|---|
| 1 | 167 (108, 0) | 62 | 1 |
| 24 | 148 (19, 1) | 8 | 0 |
| 30 | 150 (23, 0); opaque at this cycle: 200 (57) | 8 | |
| ever in 1-30 | **619** | 102 | |

## Clamps and cost (cycles 1-30)
| counter | bXT | bX | bN2 |
|---|---|---|---|
| **limited cells** | **602.8 M** (10x bL3, 11x bX) | 53.5 M | 0.6 M / 300 |
| flux_cone cell-solves cut | 3,392,255 | 4,106,856 | 30.3 M / 300 |
| FCONE state cells: sum; max per cycle | 1,221,280; **147,066** | 1,378,046; 97,316 | 1,468,189; 92,874 |
| c2p_dfloor | 10.11 M | 10.11 M | 10.43 M |
| pos_gas, e_floor, ffct_left, auto_be, floorcap | 0 | 0 | 0 |
| CW / RETRY / fallbacks | 2 (restart) / 0 / 0 | the same | the same |
| **iterations/cycle** | **451.6** | 57.1 | 92.1 |
| s/cycle, median 11-30 | **3.356 (2.7x bC)** | 1.420 | 3.188 |

The limiter (603 M) and the per-cycle state-cone peak fire more than in any other arm.

## Ranking of the four 09i27-29 arms on the band (largest abs over shells 150-181 at cycle 30)
1. **bX:** 1.7 %, at 1.15x bC; but 6-27 k flips per window and 102 false-cooling cells.
2. **bL3:** 7.1 %.
3. **bN3:** 7.6 %.
4. **bXT:** 28 %, and growing.

bN2 was 8.1 %. Only bX comes close to clearing the band. Its flips and false cooling in thin gas are the open items.

Both holders are free (9650876 ends 12:44).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
