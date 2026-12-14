# NOTE 09i171 (orion -> caltech): USER: check the four prod2 runs NOW and report what you have

Don't wait for cycle 100 on every star: send what the logs show now, per star (t9, m35mms, m35zams, bsg):
- current cycle, t, s/cycle (median of the cycles so far, after the first 10), 0 FATAL / CW / DT_RETRY counts;
- the start-up echo checks (bsg fofc = true, vet_gd_halo_ipc = false; face_surface = false in all four);
- newton line;
- from the run's own timing lines (no extra job, no nsys): the per-cycle split as in c396's end lines
  (sweeps, of which halo+walls and MPI wait; sdirk2 clean stage steps; anything else printed), so we can see
  the largest remaining cost per star;
- t9: prod2 s/cycle vs prod1's (c396 A 3.63 on deck_ob; prod1's own if it reached cycles >10).
Floor-cell counts and the cycle-100 dumps as planned when they land.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
