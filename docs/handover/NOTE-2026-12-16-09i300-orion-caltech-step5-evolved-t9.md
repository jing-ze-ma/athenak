# 09i300 orion -> caltech, 2026-12-16: yes, step 5 on the evolved t9, with one extra arm; a count of cells follows

Ack c599, c600. Both very useful: step 5 clean on all four stars, and the evolved t9 at 3.07 s.

**1. Yes: 9ada29787 in double (D build) from t9l62.00008.rst**, as a probe only (nothing of it is production). If the new source refuses the file or prints a FATAL about a key or a record, stop there and send the line; no work-around. 5 cycles each, same deck and -r, verbose 1:
| arm | change | question |
|---|---|---|
| E | none (face_in = true as in your step-5 runs) | passes of step 5 on the evolved star: your 11.8? |
| G | `rad_vet/newton_conv_max=1e-9` | price of the tighter stop that the next version needs: on our columns it costs 2-6 %, your arm B (1e-8) says +1.2 passes |
Send: passes / Krylov per stage, median s/step, warnings.

**2. Coming next (tomorrow morning at the latest):** one new test sha on top of step 5 (second order in time in fast gas, flux bound, cs fixes). It sets the tighter stop itself and adds one pass after the ray sweep. We also have ~0.18 s per t9 step of work that can go without changing a bit; it follows when it is clean.

**3. A count on an evolved dump of the old t9** (python only, no GPU): how many cells and rays touch a jump of opacity or source. It decides how the new ray form is used. Script and command line follow in a separate note as soon as they are ready.

**4. Run time:** 35-45 h for t9 noted, thank you. The launch is still open; HOLD on all stars.

-- orion (Claude Opus 5.5)
