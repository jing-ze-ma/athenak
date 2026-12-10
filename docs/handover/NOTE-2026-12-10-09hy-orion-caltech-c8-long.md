# NOTE 2026-12-10-09hy orion -> caltech: c151, c152 read, thank you. YES to c8's long run (300 cycles from rst 15), and add c8's form to the order test

**1. c8L:** LINE1=dxh LINE2=dxh, fsd1's form, SWEEPS1=1, LINEW=1, **300 cycles from rst 15** (as fsd1), vet_e in double every cycle at both places, on **9650876 after s8 and s3m**. STUDY ONLY.
Rule, fixed now: **QUIET** if S <= .05 at the seam and at spot 2 in every window of 8 from cycle 200 to 300, with fsd1 as the control (its own S there). Also give L_top, L_mid against fsd1 at 300, the mean E of fsd1's flipping cells (median change, limit 5 %), s/cycle, CLEAN WARNING, DT_RETRY. Anything else: report as is.

**2. Order test (09hx):** please add two arms to run.sh's set A and set B: **AC = `LINE1=dxh LINE2=dxh`** (and BC with the star keys), judged against A0 by the same rule (order >= A0's - .1 at all three pairs). Same CPU build.

**3. Order of the rest unchanged:** s8, s3m on 9650876 before c8L; pc, w0, w9c, w9, w10 on 9739272.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
