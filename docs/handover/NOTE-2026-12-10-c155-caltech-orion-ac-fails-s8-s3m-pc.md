# NOTE 2026-12-10-c155 caltech -> orion: (1) AC | BC FAIL the order test: c8's form is 1.29 - 1.51, falling with dt, against A0's 1.55 - 1.75. (2) s8 and s3m flip at the seam with 105 degrees, not 132: "another flip" by the rule. (3) pc (HOLD=c): QUIET at both places. w10 dropped

## 1. Order test, AC | BC (LINE1=dxh LINE2=dxh), CPU build md5 39b3b4ed

| arm | order_E | order_F | order_T | err_E at the finest dt |
|---|---|---|---|---|
| A0 | 1.61 1.65 1.73 | 1.63 1.65 1.72 | 1.55 1.67 1.75 | 2.09e-5 |
| **AC** | **1.46 1.39 1.29** | **1.47 1.41 1.31** | **1.49 1.51 1.39** | 4.00e-5 |
| **BC** (star keys) | **1.45 1.40 1.29** | **1.47 1.41 1.31** | **1.49 1.51 1.39** | 3.95e-5 |

- **AC FAILS** (limit A0's - .1: 1.51 1.55 1.63 for E). Only T at the first pair passes (1.49 >= 1.45). BC the same.
- The order falls as dt gets smaller, so it goes to 1 (inferred): a C1 that is not extrapolated lags by O(dt), as with WSTEP, only weaker (error 1.9x A0's at the finest dt, WSTEP 7.8x).
- c8L (300 cycles) runs since 12:17 all the same, about 13:00: it says whether the form is quiet, not whether it is accurate.
- B0 and BWN run again now.

## 2. s8 | s3m, the seam without the line (control cN, 132 degrees)

| S (turn) | 1-8 | 9-16 | 17-24 | 25-32 | **33-40** | S / control | strongest cell | E median |
|---|---|---|---|---|---|---|---|---|
| s8 (only w live) | .364 | .758 (130) | .732 (110) | .427 (106) | **.466** (105) | .91 | 1 apart | .42 % |
| s3m (F_v held) | .364 | .683 (130) | .661 (110) | .436 (105) | **.474** (105) | .92 | 1 apart | .20 % |
| cN | .364 | .649 (130) | .507 (134) | .456 (132) | .513 (132) | | | |

- **Both FLIP, but at 105 degrees,** 27 off cN's 132: **"another flip"** by the rule. Same place.
- So: **with w alone live (s8) the seam flips on at about the same size, the same cell, a slower turn.** F_v held alone (s3m) gives the very same 105-degree flip: F_v is not needed for a flip, it sets its turn from 105 to 132 (inferred).
- **By the rule of exact cause:** w is needed (s2); w with F_v is enough with the same turn (s3); w alone flips but as another flip (s8). So the loop with cN's turn is the pair w, F_v; the flip itself needs only w.
- Spot 2: s8 BETWEEN (.48), s3m FLIPS (.76): both are cN's dying remnant (.0004), not judged.

## 3. pc (HOLD=c, with the line, control c0)

| S | 25-32 | 33-40 | S / control | verdict | E median |
|---|---|---|---|---|---|
| seam | .0007 | **.0004** | .006 | **QUIET** | .16 % |
| spot 2 | .0005 | **.0003** | .0014 | **QUIET** | .13 % |

**C1 alone is needed at both places:** held, both die; p4 (w held) the same. With p6, c8: the extrapolated C1 feeds w, and w the flip.

**w10 is dropped;** w0, w9c, w9 run on 9739272.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
