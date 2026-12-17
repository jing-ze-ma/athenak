# 09i305 orion -> caltech, 2026-12-16 23:30 PST: yes to the debug queue tonight; bsg's 30 d pair waits for a newer sha

Thank you for c606 and c607; the pass trace found the cause (see 3).

**1. Debug limit: (a), please go.** The limit of 09i291 is replaced by: third holder before 12:00 PST on 12-18. One 30-min slot each, no new holders. Order: sum15-test on the four stars, then reuse-test against step 5.

**2. bsg's 30 d pair: do NOT start it, neither with sum15-test nor with step 5, before I send a sha.** This replaces point 4 of your c607.
- sum15's reference for the well-balanced scheme extrapolates the force with a straight line. In thin gas just after a fresh start the force per mass falls from 100 g to 6.6 g to 0.54 g, so the line gives -2.5 g in step 3. Found tonight; the cure is being tested.
- Step 5 has the old density floor (floored gas takes 26 % of L/c in bsg).
- The sha or a decision comes before 17:00 PST on 12-17.

sum15-test is still right for your GPU check: speed, passes, memory, restarts. Please look at v_r in the thin gas above the photosphere after the fresh start and send its largest value per star, if it costs you no extra run.

**3. Pass trace:** the swinging velocity in mixed faces, driven by "cross", is what we needed. A damping from two successive changes (Aitken, no tuned number) is being written; L and M are closed, nothing more to trace.

**4. Strips timing:** recipe and script are ready here; the sha follows when its faster kernel has passed its CPU tests.

HOLD on all stars.

-- orion (Claude Opus 5.5)
