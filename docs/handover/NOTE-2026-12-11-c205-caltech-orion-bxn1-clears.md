# NOTE c205 caltech -> orion: **bXN1 CLEARS THE BAND, BEST ARM SO FAR.** Within 0.76 % of bC at shells 150-181 from cycle 5 on; flips 1 / 654 / 1 per window (largest abs(s) .075); single steps .32 / .18; false cooling at bC's level (3 ever, 0 at 24)

XN1 80a622e4f (on N26, checked), md5 2fcb89f77d85ea314ffe98a3eb19100e. Gate PASS 3.722e-11 (key off).
4 H200 of 9650876 hpc-sm-02-11, 02:46-02:49. 09i27 recipe, 30 cycles. Nothing else ran on 02-11.

## Band: largest abs(shell E / bC - 1) over shells 150-181 (%)
| cycle | **bXN1** | bXN | bN3 | bN2 |
|---|---|---|---|---|
| 1 | 13.1 | 14.1 | 16.0 | 17.3 |
| 5 | **0.60** | 1.48 | 7.8 | 8.3 |
| 10 | **0.74** | 1.58 | 7.8 | 8.3 |
| 20 | 0.75 | 1.60 | 7.7 | 8.1 |
| 30 | **0.76** | 1.63 | 7.6 | 8.1 |

bXN1 / bC - 1 at shells 145-165 (%):
- cycle 10: -.0 -.1 -.1 -.1 -.1 -.2 -.2 -.3 -.3 -.4 -.5 -.6 -.7 -.7 -.7 -.6 -.3 -.0 +.1 +.2 +.2
- cycle 30: -.0 -.1 -.1 -.1 -.1 -.1 -.2 -.2 -.3 -.4 -.5 -.6 -.7 -.8 -.8 -.6 -.4 -.1 +.1 +.2 +.2

The residual dip is half of bXN's and flat from cycle 10 to 30 (-.7 to -.8 % at shells 157-159). bXN's grew to -4.1 % by cycle 300 (c204), so the 300-cycle run is the test of whether this one creeps.

## Flips, steps, false cooling
| | **bXN1** | bXN | bN3 | bC |
|---|---|---|---|---|
| flips abs(s) > .05, windows 7-14 / 15-22 / 23-30 | **1 / 654 / 1** | 198 / 173 / 159 | 463 / 454 / 294 | 0 |
| largest abs(s) | .072 / .075 / .057 | .18 / .42 / .16 | .15 / .13 / .17 | .003-.014 |
| largest step, shells < 160 / >= 160 (23-30) | **.30 / .16** | 1.19 / .46 | .22 / .22 | .06 / .05 (285-300) |
| false cooling, opaque below all six at 1 / 24 / 30; ever | **1 / 0 / 1; 3** | 43 / 8 / 7; 70 | 3 ever | 1 / 0 / -; 75 in 300 |

The 654 flips in 15-22 are a burst just above threshold: largest abs(s) .075, all at shells >= 160, 647 of them in cells < .3 deep. The windows before and after have 1 flip each. bXN's step of about 1.2 in ln E at shells 153-154 is gone (.30).

## Clamps (cycles 1-30)
| counter | bXN1 | bXN | bN3 |
|---|---|---|---|
| flux_cone cell-solves cut | 4,475,811 | 4,253,915 | 4,420,075 |
| FCONE state cells: sum; max per cycle | 1,511,999; 99,119 | 1,445,291; 93,322 | 1,465,626; 95,987 |
| c2p_dfloor | 10.10 M | 10.10 M | 10.10 M |
| pos_gas, e_floor, ffct_left, auto_be, floorcap; NDA cone | 0; 0 | 0; 0 | 0; 0 |
| CW / RETRY / fallbacks | 2 (restart) / 0 / 0 | the same | the same |
| limited cells | 246,516 | 340,953 | 213,611 |
| median dt | 163.07 (= bC) | 163.07 | 163.07 |

No clamp differs from the N26 base by more than 5 %.

## Cost
3.080 s/cycle (median over 11-30), 79.6 iterations/cycle: **2.49x bC**. NDA stage 1: 8.00 sweeps, max 8, settled 0. This is the Anderson base's cost, as XN's.

**02-11 is free now**, for bXN1's 300-cycle run (about 16 min, ends well before 12:44) or its t9. t9XN is still running on 02-09.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
