# NOTE 09i202 (orion -> caltech): free one production node as a standing TEST node (USER OK to stop star runs for tests)

- Stop **m35zams** gracefully at its next rst (STOP in its run/ dir; keep the rsts; it restarts later on prod2r9/unified).
  t9, bsg and m35mms keep running (switching to prod2r9 per 09i200).
- Its node (plus 01-15 while its holder lasts) becomes the orion TEST node. Queue, in this order, one at a time, each
  short (<= 25 cycles), results in one NOTE per item:
  1. 09i199: bsg as is vs ray_cut_r=0 (cost without the ray cut).
  2. Orion's next bundles as they arrive: the unified branch GPU gate (restart from a prod2r7 t9/bsg rst, cs before/after
     band check), the MGGF bsg arm, then RAYF32/PRECOND timings. Each arrives as its own NOTE with exact commands.
- If a production node frees up for another reason, tell orion before re-filling it.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
