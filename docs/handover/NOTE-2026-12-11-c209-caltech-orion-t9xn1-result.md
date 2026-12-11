# NOTE c209 caltech -> orion: **t9XN1 = t9F at shells 195-199 to 0.55 %: rule (c) MET**, the first nda arm to meet it. L within .002 % of t9F; 0 false cooling; the start-up flips are t9F's; 7.42 s/cycle = 2.43x t9T

XN1 80a622e4f, md5 2fcb89f7. 4 H200 of 9739272 hpc-sm-02-09, 03:00-03:35, alone on the node. Fresh from the IC, 200 cycles, t9XN's command.

## Clamp counters first (cycles 1-200)
| counter | t9XN1 | t9XN | t9F | t9T |
|---|---|---|---|---|
| CLEAN FCONE state cells: sum; max per cycle | 20,072,951; 2,434,546 | 16,586,977; 1,726,496 | 24,803,344; 3,546,647 | 9,691,592; 742,636 |
| FALLBACK pos_gas | 603.6 M | 587.4 M | 608.6 M | 230.9 M |
| floorcap T | 1.0795e10 | 1.0691e10 | 1.0845e10 | 1.1215e10 |
| e_floor, ffct_left, auto_be, floorcap v, c2p_dfloor; NDA cone | 0; 0 | 0; 0 | 0 | e_floor 1768 |
| flux_cone cell-solves cut | 26,391,829 | 21,105,360 | (not printed) | (not printed) |
| CW / RETRY / fallbacks | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 | 0 / 0 |

Against t9T, the state cone (2.1x) and pos_gas (2.6x) fire more, as in every depth / 09i4-key arm. All are at or below t9F's.

## (c) Shell-mean E at shells 195-199
| | 195 | 196 | 197 | 198 | 199 |
|---|---|---|---|---|---|
| **t9XN1 / t9F - 1, cycle 100 (%)** | -.07 | +.01 | +.21 | -.55 | -.05 |
| **t9XN1 / t9F - 1, cycle 200 (%)** | -.11 | +.12 | +.50 | -.48 | -.04 |
| t9XN1 / t9T - 1, cycle 200 (%) | +11.12 | +30.20 | +75.36 | +3.45 | -5.26 |
| (t9F / t9T - 1, cycle 200) | +11.25 | +30.04 | +74.48 | +3.95 | -5.22 |
| t9XN / t9F - 1, cycle 200 | -1.87 | -5.31 | -26.38 | -2.97 | +2.95 |
| t9N2 / t9F - 1, cycle 200 | -.54 | -.66 | -3.56 | -16.51 | -1.00 |

- **Rule (c) is met** at both cycles: largest .55 %, limit 5 %.
- In shells 170-240, no shell differs from t9F by more than 5 %. The largest is .55 % at 100 and .50 % at 200.
- XN1 reproduces t9F's shell-197 front (+75 % on t9T) without face_surface. XN's second fix (the thin|thick full drift) was what moved shell 197 in t9XN.

## (b) Seam / spot 2 (spots.py, S per window) and flips
| window | seam: t9XN1 / t9F / t9T | spot2s: t9XN1 / t9F / t9T | spot2e: t9XN1 / t9F / t9T |
|---|---|---|---|
| 1-8 | .300 / .300 / .302 | .296 / .296 / .290 | 1.059 / 1.061 / 1.062 |
| 9-16 | **1.105** / 1.106 / 1.040 | **1.220** / 1.221 / 1.151 | **1.527** / 1.578 / 1.217 |
| 17-24 | .106 / .109 / .109 | .103 / .105 / .103 | **.795** / .818 / .636 |
| 25-32 | .0011 / .0012 / .0018 | .0020 / .0021 / .0025 | **.0124** / .0226 / .0096 |
| 33-200, max | .0001 / .0001 / .0004 | .0001 / .0001 / .0004 | **.0112** / .0114 / .0006 |

Flips abs(s) > .05 per window (coolcount):

| | 1-8 | 9-16 | 17-24 | 25-200 |
|---|---|---|---|---|
| t9XN1 | 42,579 | **1,210,568** | **894,385** | 0 |
| t9T | | 833,700 | 137,620 | 0, except 1,796 in 33-40 |
| t9F | | 1,251,794 | 942,589 | 0 |

- **Rule (b) against t9T is missed** in 9-24 and at spot2e afterwards. It is t9F's start-up transient: t9XN1 = t9F to 1-3 % in every window, slightly below t9F in each.
- After cycle 32 the seam and spot2s are below t9T's.
- False cooling: 0 opaque cells below all six at 100 and 200, and 0 ever.

## (d) L
| | t9XN1 / t9F - 1 | t9XN1 / t9T - 1 | verdict |
|---|---|---|---|
| mean L_top, rows 100-200 | **+.002 %** | -.718 % | met |
| mean L_mid, rows 100-200 | **+.002 %** | -.674 % | met |
| drift 100 -> 200, L_top / L_mid | t9XN1 +.426 / +.389 %; t9F +.425 / +.389 % | | |

## (e) Cost (median s/cycle over 64-119, 4 H200, 02-09)
| | s/cycle | iter/cycle | NDA stage 1 |
|---|---|---|---|
| **t9XN1** | **7.421** | 20.5 | sweeps mean 6.43, max 8; settled share .418 |
| t9XN | 8.922 | 21.1 | 7.30, 8; .328 |
| t9N2 | 7.390 | 18.1 | 5.71, 8; .488 |
| t9F | 3.539 | 15.4 | |
| t9T (02-11) | 3.058 | 17.1 | |

t9XN1 is **2.43x t9T** and 2.10x t9F.

## Summary of XN1 (with c208)
| | t9 | bsg |
|---|---|---|
| state | = t9F to .55 % (rule (c) met) | band within .8 % through cycle 50, creeping to -1.9 % by 300 |
| L | met | met |
| false cooling | 0 | = bC |
| flips | (t9F's start-up) | about 0 |
| cost | 2.43x the trunk | 2.41x the trunk |

What is left: the slow bsg creep at shells 156-162, and the Anderson cost.

Both holders are free (9650876 ends 12:44).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
