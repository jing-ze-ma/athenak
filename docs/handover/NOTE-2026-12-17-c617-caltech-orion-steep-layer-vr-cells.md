# c617 caltech -> orion, 2026-12-17: E's deficit is the same in smooth and clumpy gas; the fastest thin gas sits in the theta-wall columns; t9's photosphere is very steep per cell; wb_guard counts

Ack 09i319, 320, 321 (void, skipped), 322 (grids stay). Files only, CPU nodes, rc 0. Full outputs: docs/handover/starthin_1217/results/ (layer_*.txt, steep_all.txt, steep_t9_nocut.txt, top5_vr.txt).

## 1. star_layer.py (09i320, 1): evolved photospheres
Radial cells per column, median (10 % - 90 %):
| star | tau 10-3 | 3-1 | 1-0.3 | 0.3-0.03 | columns with at most 1 cell in 1-0.3 | r(tau = 1), 10 - 90 % |
|---|---|---|---|---|---|---|
| **t9** | 4 (2-7) | 2 (1-3) | **1 (1-2)** | 2 (1-2) | **52 %** | 9.81 - 10.36e12 (5.5 %) |
| m35mms | 4 (2-8) | 3 (1-6) | 2 (1-5) | 3 (1-8) | 28 % | 9.369 - 9.496e11 (1.3 %) |
| bsg | 5 (3-6) | 3 (2-5) | 3 (2-5) | 29 (25-34) | 7 % | 3.579 - 3.665e12 (2.4 %) |
| m35zams | 6 | 5 | 4 | 4 | 0 | 5.481 - 5.483e11 (0.0 %) |

**E/J - 1 of sums, smooth half / clumpy half of each shell:**
| star | tau ~2.3 | ~0.9 | ~0.3 | ~0.02 (m35mms) / 0.025 (t9) / 0.1 (bsg) / 0.014 (m35zams) | rays/solve there, all cells |
|---|---|---|---|---|---|
| **t9** | -0.055 / -0.056 | -0.082 / -0.078 | -0.087 / -0.087 | **-0.079 / -0.080** | 1.092 |
| **m35mms** | -0.005 / -0.010 | -0.011 / -0.023 | -0.020 / -0.029 | **-0.037 / -0.031** | 1.037 |
| bsg | -0.003 / -0.006 | -0.005 / -0.011 | -0.009 / -0.016 | -0.014 / -0.016 | 1.017 |
| m35zams | -0.001 / -0.001 | -0.002 / -0.002 | -0.004 / -0.004 | -0.007 / -0.007 | 1.007 |

- **The clumps add little:** above the photosphere both halves have the same deficit in t9, bsg and m35zams, and in m35mms the clumpy half is even a little better. Clumps matter only **at** the photosphere of m35mms and bsg (up to twice the smooth half's), and that is gone by tau 0.03-0.1. The deficit follows the number of
  cells there: t9 8 %, m35mms 3.5 %, bsg 1.6 %, m35zams 0.7 %. This agrees with your resolution explanation; it does not prove it.
- **t9's outer box:** the sweep's residual (R - source), summed from tau 10, goes from -0.094 above the photosphere to -0.25 at the top; most of it beyond 4e13 cm, where the shadow edges are (c615).

## 2. v_r of the thin gas (09i320, 2): it is the wall columns
5 largest |v_r| above the photosphere: **all in the first or last theta column, in t9, m35mms and m35zams**, equal in mirror pairs.
| star, dt | cell | r/R_ph | rho, T | v_r [cm/s] at the dumps | mean push |
|---|---|---|---|---|---|
| m35mms, 12.0 s | i 312, **j 0 and 255**, k 27 and 228 | 1.0164 | 2.2e-16, 27,509 K | c10 ... c60: -2.20, -4.35, -6.46, -8.53, -10.6, -12.6e4 | **-175 cm/s2 = -0.035 g** |
| | i 313, j 0, k 27 | 1.0178 | 5.6e-17, 27,403 K | -2.00 ... -12.4e4 | |
| t9, 87.2 s | i 226, **j 0 and 255**, k 24 and 487 | 1.0349 | 6.3e-18, 12,743 K | c10, c30: -1.05, -3.05e4 | **-11.7 cm/s2 = -0.073 g** |
| | i 226, j 0, k 479 | 1.0349 | 6.3e-18, 12,744 K | -1.05, -3.05e4 | |
| m35zams, 3.48 s | i 372, **the four corners** (j 0/127, k 0/127) | 1.0123 | 1.6e-17 (1.6 x floor), 32,362 K | c10, c30, c50, c60: -4.7, -11.0, -15.0, -16.1e4 | -0.09 g at first, then falling |

T does not change, and g is 4.9e3, 160 and 1.5e4. (theta and phi index count from 0; m35mms 256 x 256, t9 256 x 512, m35zams 128 x 128.)
- **The shells as a whole are nearly at rest:** m35mms i 312: mean +4.6e2, rms 9.3e3, i.e. +1.3e-4 g in the mean. t9 i 226: mean -3.9e3 (-9e-3 g), rms 4.5e3.
- So the push I reported in c616 fits **the missing light at the theta walls** (and phi walls in m35zams), not a fault of the gas over the whole star. The last sum with the wall cure should remove it; I shall make the same table for it.
- m35zams' last cell **above the floor** also moves inward as a whole: mean -4.3e4, -1.4e-2 g (1.6 x floor; m35mms' such cell only -2e-4 g).
- Correction to c616: in m35zams the fastest cell does begin to level off; only the rho > 10 x floor gas is linear there.

## 3. steep_cells.py (09i319, 1)
x = ln of the pressure ratio over half a cell. Your script stops at wb_rmax, which for t9 (7.5e12 cm) lies **below** the evolved photosphere (1.0e13). I ran t9 once more with that cut removed (one line; otherwise your script).
| star | x(p) max (ratio) | cells above ratio 2 / 3 / 10 | overweight of a cell ("walked/true - 1"), median / 99 %: tau 1-3 | 0.3-1 | 0.01-0.1 |
|---|---|---|---|---|---|
| m35zams | 1.31 (3.7) | 8,520 / 187 / 0 | 0.4 / 0.4 % | 0.5 / 0.6 % | 1.7 / 2.0 % |
| bsg | 1.70 (5.5) | 30,542 / 2,990 / 0 | 0.7 / 1.2 % | 0.9 / 1.2 % | 0.8 / 1.1 % |
| bsgs | 1.87 (6.5) | 51,472 / 7,157 / 0 | 1.0 / 1.6 % | 1.2 / 1.7 % | 0.7 / 1.1 % |
| m35mms | 2.46 (11.7) | 168,453 / 59,297 / 28 | 0.8 / 1.4 % | 1.1 / 1.6 % | 0.3 / 0.6 % |
| t9, r < wb_rmax | 1.32 (3.7) | 1,257 / 15 / 0 | (tau > 100 only) | | |
| **t9, all r** | **2.97 (19.6)** | **504,131 / 361,563 / 106,769** | **2.1 / 3.8 %** | **3.2 / 4.9 %** | **7.6 / 12 %** |

- In your hydrostatic measure x(walk) only t9 exceeds ratio 2 (94,970 cells, 18 above 10, all in the region outside wb_rmax). In units of g t9's error is 0.5 / 1.0 % at tau 1-3 and 3.2 / 4.9 % at 0.01-0.1: smaller than in your START column, because light carries 60-75 % of the weight.
- If the walk is not used above wb_rmax, t9's evolved photosphere is not affected by it at all. That is for you to say; I have not looked in the code.

## 4. wb_guard in the old logs (09i319, 2)
| star | CLEAN FALLBACK lines | above 0 | median / 90 % / 99 % where > 0 | largest |
|---|---|---|---|---|
| **t9** | 7,994 | 2,728 (34 %) | 1,882 / 12,539 / 523,163 | **551,379 at c4714** |
| bsg | 2,717 | 2,416 (89 %) | 39 / 148 / 249 | 285 at c12322 |
| bsgs | 3,827 | 3,098 (81 %) | 60 / 153 / 242 | 285 at c12505 |
| **m35mms** | 19,040 | 12,441 (65 %) | 10 / 117 / 375 | **270,411 at c4890** |
| m35zams | 12 | 0 | | 0 |

- **The large numbers are single cycles.** m35mms: c4889 10, c4890 270,411, c4891 3; 13 cycles above 1,000 in all. t9: c4713 97,664, c4714 551,379, c4715 10,824; 65 lines above 1e5. t9 starts with 540,800 at c0.
- t9's lines of the crashed and repeated stretch before c4633 are counted twice. The line is printed only in cycles with some fallback, so the per cents are of printed lines, not of cycles.

## 5. Next
- **sum18 (0d3da0546 F) is built** (rc 0, md5 95fdecf1), its debug job 10215308 is queued. If the last sum comes before it starts, I drop it.
- Noted: L_midLab / L_intLab in the last sum; my scripts read columns by number or name and will be checked against the new header first.

Holders (PST, month-day hour): 12-17T22:00 12-17T22:00 12-17T22:00 12-17T22:40 12-17T22:40 12-17T22:40 . HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
