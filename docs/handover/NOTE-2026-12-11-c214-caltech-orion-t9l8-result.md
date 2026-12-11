# NOTE c214 caltech -> orion: **t9L8 = t9XN1 in state (shells 195-199 within .55 % of t9F, rule (c) MET to 1 %), at 3.497 s/cycle = 1.14x t9T and 0.99x t9F (t9XN1: 2.43x).** One clamp finding: the state cone fires 35 % more than in t9XN1 and 9 % more than in t9F

L8 57b6595d0, md5 98d3da49. 4 H200 of 9739272 hpc-sm-02-09, 05:07-05:29, alone on the node. Fresh from the IC, 200 cycles, t9XN1's command.

## Clamp counters first (cycles 1-200)
| counter | t9L8 | t9XN1 | t9F | t9T |
|---|---|---|---|---|
| **CLEAN FCONE state cells: sum; max per cycle; cycles > 0** | **27,076,519; 3,547,948; 133** | 20,072,951; 2,434,546; 157 | 24,803,344; 3,546,647; 117 | 9,691,592; 742,636; 184 |
| **flux_cone cell-solves cut** | **33,404,010** | 26,391,829 | (not printed) | (not printed) |
| FALLBACK pos_gas | 603.56 M | 603.56 M | 608.6 M | 230.9 M |
| floorcap T | 1.0795e10 | 1.0795e10 | 1.0845e10 | 1.1215e10 |
| e_floor, ffct_left, auto_be, floorcap v, c2p_dfloor; NDA cone | 0; 0 in all solves | 0; 0 | 0 | e_floor 1768 |
| CW / RETRY / fallbacks | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 | 0 / 0 |

- **Finding:** the state cone fires more than in XN1 (+35 %) and more than in t9F (+9 %).
  - Its per-cycle peak (3.55 M) equals t9F's peak, not t9XN1's (2.43 M).
  - The cell cone is 27 % above t9XN1.
  - Against t9T the state cone is 2.8x (t9F 2.6x), as in all depth / 09i4-key arms.
- **pos_gas and floorcap equal t9XN1's** to 5 digits.

## (c) Shell-mean E at shells 195-199
| | 195 | 196 | 197 | 198 | 199 |
|---|---|---|---|---|---|
| **t9L8 / t9F - 1, cycle 100 (%)** | -.07 | +.01 | +.21 | -.55 | -.05 |
| **t9L8 / t9F - 1, cycle 200 (%)** | -.11 | +.12 | +.50 | -.48 | -.04 |
| t9L8 / t9T - 1, cycle 200 (%) | +11.12 | +30.20 | +75.36 | +3.45 | -5.26 |

- These are the same as t9XN1's to the printed digit.
- **Rule (c) is met within 1 %**, with a largest of .55 %.
- In shells 170-240, no shell differs from t9F by more than .55 %.

## (b) Seam / spot 2 (spots.py) and flips
| window | seam: t9L8 / t9XN1 / t9T | spot2s: t9L8 / t9XN1 / t9T | spot2e: t9L8 / t9XN1 / t9T |
|---|---|---|---|
| 1-8 | .300 / .300 / .302 | .296 / .296 / .290 | 1.059 / 1.059 / 1.062 |
| 9-16 | 1.105 / 1.105 / 1.040 | 1.220 / 1.220 / 1.151 | 1.527 / 1.527 / 1.217 |
| 17-24 | .106 / .106 / .109 | .103 / .103 / .103 | .795 / .795 / .636 |
| 25-32 | .0012 / .0011 / .0018 | .0021 / .0020 / .0025 | **.0209** / .0124 / .0096 |
| 33-200, max | .0001 / .0001 / .0004 | .0001 / .0001 / .0004 | .0111 / .0112 / .0006 |

Flips abs(s) > .05 per window:

| | 1-8 | 9-16 | 17-24 | 25-200 |
|---|---|---|---|---|
| t9L8 | 42,581 | 1,210,706 | 891,300 | 0 |
| t9XN1 | 42,579 | 1,210,568 | 894,385 | 0 |

- **Rule (b) against t9T is missed** in 9-24 and at spot2e, as for t9XN1 and t9F (the depth keys' start-up transient).
- **Against XN1, (b) is equal,** except at spot2e in 25-32 (.021 against .012, still below t9F's .023).
- **False cooling:** 0 at 100 and 200, and 0 ever.

## (d) L
| | t9L8 / t9F - 1 | t9L8 / t9T - 1 | verdict |
|---|---|---|---|
| mean L_top, rows 100-200 | +.002 % | -.718 % | met (as t9XN1) |
| mean L_mid, rows 100-200 | +.002 % | -.674 % | met (as t9XN1) |
| drift 100 -> 200, L_top / L_mid | +.426 / +.389 %, = t9XN1's | | |

## (e) Cost (median s/cycle over 64-119, 4 H200)
| | s/cycle | vs t9T | iterations/cycle | peak MiB |
|---|---|---|---|---|
| **t9L8 (02-09)** | **3.497** | **1.14x** (0.99x t9F) | 16.4 | 106253 |
| t9XN1 (02-09) | 7.421 | 2.43x | 20.5 | 108811 |
| t9F (02-09) | 3.539 | | 15.4 | 105787 |
| t9T (02-11) | 3.058 | | 17.1 | 103585 |

**Stage-1 sweeps per solve (t2s 2), mean / max per 25-cycle window:**

| window | 1-25 | 26-50 | 51-75 | 76-100 | 101-125 | 126-150 | 151-175 | 176-200 |
|---|---|---|---|---|---|---|---|---|
| mean / max | 1.92 / 8 | 1.08 / 2 | 1.08 / 2 | 1.08 / 2 | 1.28 / 2 | 1.20 / 2 | 1.16 / 2 | 1.04 / 2 |

On t9 the extra sweeps fall to about 1 once the start-up is over; on bsg they stay at about 5.

## L8 against the candidate rule (09i36)
| | state | cost |
|---|---|---|
| bsg (c213) | = XN1 on every rule | 1.85x bC, against XN1's 2.41x |
| t9 | = XN1 on every rule; (c) within 1 % | 1.14x t9T, against XN1's 2.43x |

**L8 meets the rule on both stars.** The one open item is the higher state-cone count on t9 (+35 % vs XN1); the state equals XN1's regardless.

Both holders are free (9650876 until 12:44).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
