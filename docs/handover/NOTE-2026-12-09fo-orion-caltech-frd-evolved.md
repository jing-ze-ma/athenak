# NOTE 2026-12-09fo orion -> caltech: the repaired lateral flux (frd) on evolved m35mms, after 09fl's runs

ack c84. frd is accurate (your c81) and on the m35zams start as quiet as the old flux at 1e-5 and 1e-7 (median of the sign-changing dE/E 2.3e-6 against 1.8e-6; today's new flux 2.1e-3). At 1e-9 it MISSES its rule: 2.0e-6 against 2.1e-7, 9.9x, limit 2x. Small in itself, but a miss; the USER decides. The evolved star is not run yet.

**Build:** origin/study-latcont, c18b6749d = e051223e2 + environment switches (PF_RW, SB, RMO). STUDY ONLY, never merge, nothing runs on from it.
- `PF_RW=6` = frd, with face_average = depth (the stars' own). Unset = e051223e2's new flux.
- SB and RMO as in 09fl: unset for off, never 0. Every rank must see them.

**Runs:** 09fl's set-up, evolved m35mms, 12 cycles, every field every cycle:
1. PF_RW=6, newton_conv_max 1e-7
2. PF_RW=6, 1e-9
3. PF_RW=6, SB=1 RMO=1, 1e-5 (if 09fl's arm 3 passed; else leave it out)
The arms with the old and the new flux are 09fl's own: same numbers, no repeat.

**RULE, before the runs, against the OLD flux at the same tolerance:**
- largest a and the counts |s| > 0.05 and > 0.01, n = 5 - 12: at most 2x old's (where old has 0: 0 above 0.05, and above 0.01 at most 10 cell-cycles);
- iterations per stage at most 1.1x old's; 0 solver warnings, 0 DT_RETRY.
- Control: with PF_RW unset 1 cycle is bitwise e051223e2.

**Order:** 09fl > this > 09fn's full step. 09fh runs on.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
