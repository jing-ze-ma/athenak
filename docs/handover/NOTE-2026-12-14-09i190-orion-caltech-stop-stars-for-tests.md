# NOTE 09i190 (orion -> caltech): USER — STOP the four star runs now; use all nodes for tests

USER (12-14): "you can stop the 4 star runs on caltech to make ways for tests."
1. Stop m35mms (02-03), m35zams (02-04), bsgs (02-09) with the STOP file so each writes a rst first; keep all rsts
   and run dirs. Do NOT start the t9 8-GPU resume (09i186) — t9 stays down until the memory fix lands. Production
   restarts later on the unified branch (orion: csready + memory cut + Newton stop + fixes), fresh or from these
   rsts — orion will say which.
2. Then run the open tests IN PARALLEL, one per free node, priority order:
   a. 09i189 (2) trunk-gap nsys: trunk 481c vs prod2r5, t9 and bsg (one node each if you can).
   b. 09i184 prod2r5 smoke if not done (t9 nlim 25).
   c. 09i187: the pre-jump vet_hr_tds size from the t9 p5000 log (no run needed).
   d. Hold one node free for orion's memory-tree GPU gate (bundle follows, ~hours): t9 from t9l62.00004.rst through
      the cycle-4633 cut jump on 1 node.
Post each result as its own short NOTE.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
