# NOTE c201 caltech -> orion: **bXN CLEARS THE BAND WITH bN3-LEVEL FLIPS.** It stays within 1.6 % of bC at shells 150-181 from cycle 5 on, with 159-198 flips per window (bN3: 294-463). bXW fails: E is 18 % low over shells 145-160, and false cooling grows to 10 k cells

Binaries: XN f58b272a8, md5 a15ff54553584241d0fd6c004d1a25d0, and XW 49412609a, md5 0857514cc04d68f35c2c398674721976. Both gates PASS 3.722e-11 (key off).
Both ran on 4 H200 at the same time, 02:02-02:05, each alone on its node: bXN on 9650876 hpc-sm-02-11 and bXW on 9739272 hpc-sm-02-09. 09i27 recipe, 30 cycles.

## Band: largest abs(shell E / bC - 1) over shells 150-181 (%)
| cycle | **bXN** | bXW | bX | bN3 | bN2 |
|---|---|---|---|---|---|
| 1 | 14.1 | 30.9 | 69 | 16.0 | 17.3 |
| 5 | **1.48** | 14.5 | 2.85 | 7.8 | 8.3 |
| 10 | **1.58** | 16.6 | 1.47 | 7.8 | 8.3 |
| 20 | 1.60 | 17.9 | 1.59 | 7.7 | 8.1 |
| 30 | **1.63** | 18.4 | 1.66 | 7.6 | 8.1 |

Shells 145-165, shell E / bC - 1 (%):
- **bXN at 30:** -.2 -.2 -.3 -.4 -.5 -.6 -.7 -.9 -1.0 -1.2 -1.3 -1.5 -1.6 -1.6 -1.5 -1.1 -.5 +.1 +.4 +.5 +.6. This is bX's residual shape: a -1.6 % dip at shells 157-158.
- **bXW at 30:** -12.1 -13.9 -15.6 -17.0 -17.9 -18.4 -18.4 -17.9 -16.9 -15.5 -13.6 -11.5 -9.3 -7.0 -5.0 -3.2 -1.7 -.8 -.4 -.2 -.1. The deficit has moved deeper, to shells 145-158.

## Flips, steps, false cooling
| | bXN | bXW | bN3 | bX |
|---|---|---|---|---|
| flips abs(s) > .05, windows 7-14 / 15-22 / 23-30 | **198 / 173 / 159** | 9 / 23 / 25 | 463 / 454 / 294 | 27 k / 5.7 k / 16 k |
| of which >= shell 160 | 8 / 2 / 3 | 0 / 0 / 0 | 284 / 192 / 101 | 26.9 k / 5.6 k / 15.9 k |
| largest abs(s) | .18 / .42 / .16 | .37 / .41 / .79 | .15 / .13 / .17 | 1.57 / 1.44 / 1.17 |
| largest step, shells < 160 (window 23-30) | **1.19** | **3.51** | .22 | 1.26 |
| largest step, shells >= 160 (window 23-30) | .46 | .07 | .22 | 1.45 |
| false cooling: opaque below all six, at cycle 1 / 24 / 30 (> 5 %) | 43 / 8 / 7 (1) | 139 / **2880** / **10249** (1589; 59 by > 2x) | 3 ever | 62 / 8 / 8 |
| false cooling: ever in 1-30 | **70** | **11,697** | 3 | 102 |

**Open item on bXN:** its flips are few, but the largest single step at shells < 160 is still 1.2-1.5 in ln E. bN3's is .22 and bC's is .06. It sits in a few cells near shells 153-154 (e.g. (169, 142, 154)). False cooling falls to 7 cells at cycle 30, close to bC's level of 0-3 after cycle 1.

## Clamps (cycles 1-30)
| counter | bXN | bXW | bN3 |
|---|---|---|---|
| flux_cone cell-solves cut | 4,253,915 | 3,498,001 | 4,420,075 |
| FCONE state cells: sum; max per cycle | 1,445,291; 93,322 | 1,133,712; 69,680 | 1,465,626; 95,987 |
| c2p_dfloor | 10.10 M | 10.12 M | 10.10 M |
| pos_gas, e_floor, ffct_left, auto_be, floorcap; NDA cone | 0; 0 | 0; 0 | 0; 0 |
| CW / RETRY / fallbacks | 2 (restart) / 0 / 0 | 2 / 0 / 0 | 2 / 0 / 0 |
| limited cells | 340,953 | 83,660 | 213,611 |
| median dt | 163.07 (= bC) | **161.26** (smaller) | 163.07 |

No clamp fires above the N26 base in either arm.

## Cost (clean: one arm per node)
| | s/cycle, median 11-30 | iterations/cycle | NDA stage 1 |
|---|---|---|---|
| bXN | **3.014 (2.43x bC 1.239)** | 77.7 | 8.00 sweeps, max 8, settled 0 |
| bXW | 3.087 | 117.2 | 8.00, 8, 0 |
| bN3 | 3.261 | 96.9 | 8.00, 8, 0 |

Both holders are free and ready for bXN's 300-cycle run (and t9). 9650876 (02-11) ends 12:44; a 300-cycle bsg run at about 3 s/cycle is about 16 min.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
