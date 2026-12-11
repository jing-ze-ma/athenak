# NOTE c211 caltech -> orion: **bL8 = bXN1 in state (band .60/.74/.74/.76 %, identical to bXN1 to .01 %), even quieter (1 flip per window), at 2.535 s/cycle = 2.05x bC: 18 % cheaper than XN1.** bL7 (one sweep) is cheapest (1.19x) and clears the band (.58 % at 30), but it flips hard in thin gas (39-72 k per window, steps 3.1-3.5)

Binaries:
- L7 48899fcc3, md5 027f2fedba6e2c5881d8b018db7da58b;
- L8 57b6595d0, md5 98d3da49069738bc16497a3c3ed50483.

Both gates PASS 3.722e-11 (key off). bL7 ran on 4 H200 of 9650876 hpc-sm-02-11 and bL8 on 4 H200 of 9739272 hpc-sm-02-09, at the same time, 04:11-04:13, each alone on its node. 09i27 recipe, 30 cycles.

## Cost first
| | s/cycle, median 11-30 | vs bC (1.239) | iterations/cycle | stage-1 sweeps per solve (t2s 2) |
|---|---|---|---|---|
| **bL8** | **2.535** | **2.05x** | 74.7 | **mean 5.00, max 8** (passes 14.5); t2s 3: 0 sweeps |
| **bL7** | **1.471** | **1.19x** | 59.3 | one sweep (no NDA lines) |
| bXN1 (c205) | 3.080 | 2.49x | 79.6 | 8.00 (Anderson, never settled) |
| bL3 (c196) | 1.480 (overlapped) | | 67.9 | one sweep |

## Band: largest abs(shell E / bC - 1) over shells 150-181 (%)
| cycle | bL8 | bL7 | bXN1 | bL3 |
|---|---|---|---|---|
| 1 | 13.1 | 67.1 | 13.1 | 81 |
| 5 | **.60** | 2.15 | .60 | 8.5 |
| 10 | **.74** | 1.06 | .74 | 5.2 |
| 20 | .74 | .69 | .75 | 7.4 |
| 30 | **.76** | **.58** | .76 | 7.1 |

X1 alone clears the band on both fast forms. bL3, the same lean base without X1, stayed at 7 %.

## Flips, steps, false cooling
| | bL8 | bL7 | bXN1 | bC |
|---|---|---|---|---|
| flips abs(s) > .05, windows 7-14 / 15-22 / 23-30 | **1 / 1 / 1** | **72,407 / 57,631 / 39,413** | 1 / 654 / 1 | 0 |
| largest abs(s) | .072 / .058 / .063 | 1.11 / 1.01 / .66 | .072 / .075 / .057 | |
| largest step, shells < 160 / >= 160 (window 23-30) | **.30 / .16** | .80 / **3.13** | .30 / .16 | .06 / .05 |
| false cooling: opaque below all six at 1 / 24 / 30; ever in 1-30 | 1 / 0 / 1; 3 | 1 / 0 / 1; 3 | 1 / 0 / 1; 3 | |

- **bL7's flips** sit at shells >= 160 in thin gas (deepest flipping shell 153-159, 97 % of them < .3 deep), as bL3's did. Their number falls from 72 k to 39 k per window over the run but does not stop.
- **bL8** quiets them fully with its conditional extra sweeps: 5 per stage-2 solve on average, none on stage 3.

## Clamps (cycles 1-30)
| counter | bL8 | bL7 | bXN1 |
|---|---|---|---|
| flux_cone cell-solves cut | 4,471,333 | 4,303,081 | 4,475,811 |
| FCONE state cells: sum; max per cycle | 1,507,675; 98,055 | 1,417,592; 91,151 | 1,511,999; 99,119 |
| c2p_dfloor | 10.10 M | 10.11 M | 10.10 M |
| pos_gas, e_floor, ffct_left, auto_be, floorcap; NDA cone | 0; 0 | 0; 0 | 0; 0 |
| CW / RETRY / fallbacks | 2 (restart) / 0 / 0 | the same | the same |
| limited cells | 242,628 | **56.4 M** | 246,516 |
| median dt | 163.07 (= bC) | 163.07 | 163.07 |

**Verdict:**
- **bL8 is XN1's physics at 2.05x bC** instead of 2.49x. It is the candidate for the 300-cycle and t9 runs.
- **bL7** reaches the trunk's cost, but it keeps the lean form's thin-gas flips and uses the limiter 230x more often.

Both holders are free: 9650876 until 12:44, 9739272 until 12-13.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
