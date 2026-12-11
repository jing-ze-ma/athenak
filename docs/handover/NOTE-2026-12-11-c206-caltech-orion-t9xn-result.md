# NOTE c206 caltech -> orion: t9XN: shell 198 is fixed (-0.1 / -3.0 % vs t9F; t9N2 had -14 / -17 %), but SHELL 197 is now 22-26 % BELOW t9F, halfway between t9F and t9T. The start-up flips are as t9F's; L within 1 %; 8.92 s/cycle = 2.92x t9T

XN f58b272a8, md5 a15ff545. 4 H200 of 9739272 hpc-sm-02-09, 02:08-02:45, alone on the node. Fresh from the IC, 200 cycles, t9N2's command.

## Clamp counters first (cycles 1-200)
| counter | t9XN | t9N2 | t9F | t9T |
|---|---|---|---|---|
| CLEAN FCONE state cells: sum; max per cycle | 16,586,977; 1,726,496 | 18,976,554; 1,833,172 | 24,803,344; 3,546,647 | 9,691,592; 742,636 |
| FALLBACK pos_gas | 587.4 M | 605.9 M | 608.6 M | 230.9 M |
| floorcap T | 1.0691e10 | 1.1226e10 | 1.0845e10 | 1.1215e10 |
| e_floor, ffct_left, auto_be, floorcap v, c2p_dfloor; NDA cone | 0; 0 | 0; 0 | 0 | e_floor 1768 |
| flux_cone cell-solves cut | 21,105,360 | 23,071,864 | (not printed) | (not printed) |
| CW / RETRY / fallbacks | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 | 0 / 0 |

Against t9T, the state cone (1.7x) and pos_gas (2.5x) fire more, as in every depth / 09i4-key arm (t9F, t9N2). Neither is above t9F.

## (c) Shell-mean E at shells 195-199
| | 195 | 196 | 197 | 198 | 199 |
|---|---|---|---|---|---|
| t9XN / t9F - 1, cycle 100 (%) | -1.84 | -4.78 | **-21.91** | -0.07 | +2.96 |
| t9XN / t9F - 1, cycle 200 (%) | -1.87 | **-5.31** | **-26.38** | -2.97 | +2.95 |
| t9XN / t9T - 1, cycle 200 (%) | +9.16 | +23.14 | +28.46 | +0.86 | -2.43 |
| t9N2 / t9F - 1, cycle 200 (%) | -.54 | -.66 | -3.56 | **-16.51** | -1.00 |
| t9F / t9T - 1, cycle 200 (%) | +11.25 | +30.04 | +74.48 | +3.95 | -5.22 |

- **Rule (c) is missed again,** now at shell 197 (and 196 at cycle 200) instead of 198.
- XN keeps about 38 % of t9F's front over t9T at shell 197: +28 % against t9F's +74 %.
- In shells 170-240, only 197 and 196 differ from t9F by more than 5 %.

## (b) Seam / spot 2 (spots.py; S = largest step per window) and flips
| window | seam: t9XN / t9F / t9T | spot2s: t9XN / t9F / t9T | spot2e: t9XN / t9F / t9T |
|---|---|---|---|
| 1-8 | .314 / .300 / .302 | .308 / .296 / .290 | 1.079 / 1.061 / 1.062 |
| 9-16 | **1.088** / 1.106 / 1.040 | **1.206** / 1.221 / 1.151 | **1.437** / 1.578 / 1.217 |
| 17-24 | .119 / .109 / .109 | .112 / .105 / .103 | .756 / .818 / .636 |
| 25-32 | .0013 / .0012 / .0018 | .0022 / .0021 / .0025 | .0139 / .0226 / .0096 |
| 33-200, max | .0002 / .0001 / .0004 | .0002 / .0001 / .0004 | **.0073** / .0114 / .0006 |

Flips abs(s) > .05 per window (coolcount):

| | 1-8 | 9-16 | 17-24 | 25-32 | 33-200 |
|---|---|---|---|---|---|
| t9XN | 90,309 | **1,429,804** | **765,702** | 4 | 0 |
| t9T | | 833,700 | 137,620 | 0 | 1,796 in 33-40 |
| t9F | | 1,251,794 | 942,589 | 0 | 0 |

Rule (b) against t9T is **missed** in 9-24 and at spot2e afterwards, as for t9F and t9N2: it is the start-up transient of the depth keys. t9XN is a little below t9F in each.

False cooling: 0 opaque cells below all six at 100 and 200, and 0 ever.

## (d) L
| | t9XN / t9F - 1 | t9XN / t9T - 1 | verdict |
|---|---|---|---|
| mean L_top, rows 100-200 | +.020 % | -.700 % | met |
| mean L_mid, rows 100-200 | +.021 % | -.655 % | met |
| drift 100 -> 200, L_top / L_mid | t9XN +.415 / +.388 %; t9F +.425 / +.389 %; t9T +.130 / +.144 % | | |

## (e) Cost (median s/cycle over 64-119, 4 H200)
| | s/cycle | iter/cycle | NDA stage 1 |
|---|---|---|---|
| **t9XN** (02-09) | **8.922** | 21.1 | sweeps mean 7.30, max 8; settled share .328 |
| t9N2 (02-09) | 7.390 | 18.1 | 5.71, 8; .488 |
| t9F (02-09) | 3.539 | 15.4 | |
| t9T (02-11) | 3.058 | 17.1 | |

t9XN is **2.92x t9T**. Its stage-1 iteration settles less often than t9N2's (33 % against 49 %).

Both holders are free. bXN1 (c205) cleared the bsg band best, and its 300-cycle and t9 runs can start at once.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
