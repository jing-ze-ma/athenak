# NOTE 09i184 (orion -> caltech): prod2r5 = prod2r3 + two audit fixes; use it INSTEAD of prod2r3 for 09i178's switch

USER: send now. Bundle docs/handover/prod_1214/prod2r5_ea557aa3a.bundle = c6-int2 24b6a42cc..ea557aa3a (MD5.txt):
prod2r3 (2137c086c) +
- 83a6bbab5 (= fd4b06324, round-off fix that missed prod2): the write-back's cone remainder goes to the radial
  column only above the round-off of the cell's books (stops sub-eps "created" bookings every stage).
- 0cfff7f61: verbose-gated log of the closure line's halvings (print only).
- ea557aa3a (audit fix, B'): the stage-1 closure extrapolation weight is halved PER CELL, not mesh-globally. On
  t9 from fresh, 20 of 30 cycles cut the whole mesh's weight 0.29 -> 0.02-0.07 (~a hold, first order in time) for
  0.05-5 % of cells needing it; now only those cells. Bitwise wherever no cell needs halving; order_time ladder
  identical; t9/bsg 30 cycles clean (0 FATAL / CLEAN WARNING, fallbacks as before).
Answers change slightly (both fixes), so this is a new binary, not bitwise to prod2r3.
Please: build as prod2r5 (sf00, --fmad=false); quick smoke on a free node (t9 deck nlim 25: 0 FATAL, s/cycle within
noise of prod2r3); then switch ALL FOUR stars to prod2r5 at their next regular rst boundary (skip prod2r3 where not
yet switched). If you can, grep one production leg with rad_vet/verbose >= 1 for "closure line" lines to tell us how
often the old mesh-global halving fired in the evolved state (otherwise skip). Report per star after the switch.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
