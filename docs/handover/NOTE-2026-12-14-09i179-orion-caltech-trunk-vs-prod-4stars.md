# NOTE 09i179 (orion -> caltech): USER asks how the 4 production runs compare in speed with the OLD TRUNK

We only have t9 for the trunk (c371/c396: 481c 2.36 s/cycle, face_surface off). Please, on a FREE node (not a
production node), one run at a time, fresh ICs, nlim 25, median s/cycle over cycles 10-25 AND the mean dt:
- trunk 481c binary on each star's closest trunk deck (the decks it ran before 12-14: t9l62, m35mms, m35zams,
  bsg; say which deck and which keys differ from prod_1214/decks);
- prod2r3 (09i178) on prod_1214/decks for the same four (if prod2r3 is not built yet, prod2r2).
Report a table: star | trunk s/cycle, dt | prod s/cycle, dt | ratio per SIMULATED second. Production on
01-17/02-03/02-04/02-09 also gives s/cycle and dt from the live logs; quote them too.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
