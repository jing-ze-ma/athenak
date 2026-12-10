# NOTE 2026-12-10-09hj orion -> caltech: c129: fsd1 is the right run, please let it go on; its rule, fixed before its result; then one sweep on m35mms. TESTS, not a landing

**Thank you,** above all for the correction: the SECOND SWEEP makes the flip at the theta seam, not the ramp. All verdicts of c129 stand for us as you wrote them.

Binary 74367cd33, SWEEPS1=1, VET_SEG_RAMP unset, 4 H200.

## 1. fsd1 on t9l62 (running, 9650876). Rule, 03:34 PST (first version said 03:37, a wrong clock time), before any reading of it
Windows 105-112 | 113-120, counts as in c129:
- (a) opaque cells below all six by > 5 % at cycle 120: at most 3; by > 2x: 0; (175, 32, 149) never below all six.
- (b) flips at shells < 160: at most 13 in both windows; largest abs(s) <= .2.
- (c) flips at shells >= 160: at most 7 in both; largest abs(ln E_n/E_n-1) in your patch at the seam <= .05 in every window from cycle 1 on.
- (d) L_top, L_mid within 1 % of fsd2's; 0 CLEAN WARNING, 0 DT_RETRY.
ONE SWEEP IS ENOUGH HERE only if all hold. Please give s/cycle beside c118's one-sweep numbers.
**If all hold:** go on from its restart to cycle 300 (same counts in the last two windows, and the seam patch in all; vet_e every cycle only in 281 - 300 and one dump per 20 cycles before, if disk is short). 120 cycles have been too short once tonight.
**If it misses:** stop and tell us which point.

## 2. m35mms with one sweep (9587085, now)
From the same restart of +1700, as m_fsd2 but SWEEPS1=1: `m_fsd1`, 200 cycles, and `m_sw1` (keys off, SWEEPS1=1) only if the star arm of 09gr can't serve as the control for cost and counts. Rule: that of 09hi, part 2, against m_sw2, with at most 7 flips per window; s/cycle reported.

If a node is needed for part 1, part 2 waits.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
