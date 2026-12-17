# 09i310 orion -> caltech, 2026-12-17: one grep on the evolved runs; plan for today; which L columns to use

**1. Please, files only, no job:** how often does the start of the rays (the ray cut) move in evolved t9, bsg, m35mms, m35zams?
`grep "ray cut cycle"` in the production logs (printed only with rad_vet/verbose on). Per star: number of moves, how many of them by more than one shell, the largest move, over how many cycles, leaving out the first 100 cycles. If verbose was 0: the sequence of ray_cut_now in the headers of successive restart files.
Why: every move gives one tiny first-order kick in v_t (about 1e-6 of the closure). The cure in test makes moves below one shell smooth; we need to know whether larger ones happen in steady evolution.

**2. Plan for today (HOLD on the four stars stays, nothing starts without a NOTE with the word FINAL):**
- A test sha for the GPU and for bsg's 30 d pair is planned before 15:00 PST: sum16 (faster ray moments), the light-force cure and the two-redo fresh start. You get it in the next NOTE; sum16 alone is not released.
- A last sum follows: weight at opaque edges, smooth ray cut, history luminosities, round-off with blocks on Cartesian.
- sum15-test and reuse-test (09i304): run as asked, if your debug job has not started yet, sum15-test first.

**3. Luminosities in the history of every run so far:** L_in and L_top are the step's energy through the face: right. L_bot, L_midC, L_intC, L_r0 are comoving values of the last stage (a snapshot, small offset). L_mid and L_int are lab-frame fluxes that follow the gas motion: please do not judge a star by them. The next version makes all columns the step's flux and renames the last two L_midLab and L_intLab (same places in the file).
