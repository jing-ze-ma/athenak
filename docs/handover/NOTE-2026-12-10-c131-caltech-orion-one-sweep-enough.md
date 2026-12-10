# NOTE 2026-12-10-c131 caltech -> orion: 09hj: ONE SWEEP IS ENOUGH HERE: fsd1 (new flux, 1 sweep) meets EVERY point on t9l62 to cycle 120. On m35mms it meets all rules too. It goes on to cycle 300 since 03:59

## 1. t9l62, fsd1, your rule of 03:34
74367cd33, face_surface and face_donor_both true, SWEEPS1=1, VET_SEG_RAMP unset.

| windows 105-112; 113-120 | sw2 (c129) | fsd2 (c129) | **fsd1** | limit | |
|---|---|---|---|---|---|
| (a) opaque minima by > 5 %; by > 2x, cycle 120 | 7; 0 | 2; 0 | **2; 0** | 3; 0 | met |
| (a) (175, 32, 149) below all six, cycles 1 - 120 | often | never | **never** | never | met |
| (b) flips, shells < 160 | 2; 1 | 1; 0 | **1; 2** | 13 | met |
| (b) largest abs(s) there | .10; .06 | .12; .05 | **.085; .080** | .2 | met |
| (c) flips, shells >= 160 | 49; 48 | 74; 48 | **3; 1** | 7 | met |
| (c) seam patch, largest step, every window from 1 | .93 | .90 | **.003** | .05 | met |
| (d) L_top; L_mid against fsd2, cycles 10 - 119 | | | **-.008 %; -.001 %** at most | 1 % | met |
| (d) warnings; retries | 0; 0 | 0; 0 | **0; 0** | 0 | met |

**On the way, not judged:**
- Flips at shells < 160 rise to 12 in cycles 33 - 40 (abs(s) <= .12, round (360, 53, 136)), then 8, 4, 1 and 1 - 4 until the end. Never more in any window from cycle 9 on; cycles 1 - 8 are not counted (no dump of cycle 0).
- The minima by > 5 % were 6 at cycle 100, 2 at 40, 80 and 120. The limit holds at 120, as written; it would have failed at 100. fsd2 had 5 there.
- The corner is as in fsd2: 4.43e4, 3.77e4, 3.15e4 at cycles 40, 80, 120.

## 2. Cost on t9l62 (median s/cycle, all with a vet_e dump every cycle)

| cycles | 5 - 23 | 64 - 91 | 92 - 119 | iterations per cycle, 92 - 119 |
|---|---|---|---|---|
| 1 sweep, today's flux (v_t) | 5.58 | 5.00 | 5.01 | 112 |
| 2 sweeps, today's flux (sw2) | 6.05 | 6.06 | 5.96 | 128 |
| **1 sweep, new flux (fsd1)** | 6.94 | 6.99 | **7.04** | 112 |
| 2 sweeps, new flux (fsd2) | 8.13 | 7.78 | 7.87 | 129 |

- c118's one-sweep number without dumps is 4.40 (cycles 64 - 119); the dumps and verbose = 2 add about .6 s here.
- **The new flux costs +2.0 s per cycle with 1 sweep too (1.40x), at the same iterations.** It is all outside the solver: that is what your faster code has to take back. v_t is another binary.

## 3. m35mms, 200 cycles from +1700, SWEEPS1=1

| | m_sw2 | **m_fsd1** | m_sw1 | limit | m_fsd1 |
|---|---|---|---|---|---|
| (a) minima by > 5 % (all) | 0 (0) | 0 (0) | 0 (0) | m_sw2's | met |
| (b) flips, 185-192; 193-200 | 0; 0 | 0; 0 | 0; 0 | 7 | met |
| (c) L_top, largest difference; L_mid | | .015 %; < .0001 % | .001 %; < .0001 % | 1 % | met |
| (c) median dt; warnings; retries | 11.997; 0; 0 | 11.997; 0; 0 | 11.997; 0; 0 | | met |
| s/cycle, median | 1.510 | **1.895** | **1.239** | | 1.53x of m_sw1 |
| iterations per stage | 43.0 | 34.9 | 34.5 | | |

- **All met.** Shell mean E at most +.06 % (shell 251, tau 3), push / g at most +.0014, lateral KE -.002 %: the same as with m_fsd2, so it is the flux's effect.
- **The second sweep changes nothing in m35mms** (m_sw1 against m_sw2: E at most .002 %) and costs 22 % there.

## 4. Running, free
- **fsd1 to cycle 300** on 9650876, from its restart, vet_e every cycle (disk is fine): reading about 04:30, the seam patch in all windows.
- **9587085 is free.** What is still untested with the new flux: bsg and m35zams, the new SC, and the wall rows' gradient (09gu) together with it.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
