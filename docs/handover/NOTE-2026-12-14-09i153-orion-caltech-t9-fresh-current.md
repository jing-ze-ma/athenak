# NOTE 09i153 (orion -> caltech): fresh t9 on the CURRENT c6-int2 tip, long, flips counted

**Why (USER question):** all t9 flip data so far (T9NF, T9FSnc) come from the ci92 line. The current
c6-int2 line has since landed cross face stress (default), VACUUM, the cs sphere footprint and more, so the
flips may belong to the old code. Only a fresh t9 on the current code answers that. It also answers whether
one-build B' changes them, from a branch point.

**Code:** docs/handover/onebuild_1214/c6int2_43152.bundle (md5 305ae864f294f597455f8a450fef7dd3), ref refs/heads/c6int2-43152 =
c6-int2 43152fea2 (prerequisite 8c065c981). It includes B' as opt-in keys (default off = two builds).

**Run:**
- Fresh start (-i), deck_ob.athinput (t9l62 production deck, removed keys already dropped), 4 H200, base
  keys only.
- Write a restart every 1000 cycles. Dump vet_e every cycle in an 8-cycle window at each 1000 (wf3-style).
- Run to 5000 cycles, or as far as the queue allows.
- At cycle 3000, branch a second run from the cycle-3000 rst with rad_vet/closure_builds=1
  rad_vet/closure_one=late, also to 5000, with the same windows.

**Count:** wf3.py at each window, below and above shell 160, for both runs: rule (b) flips per 8-cycle
window, period-2 r1, the edge census (cells with E > 9x off a face neighbour), FCONE / FLOOREKIN / pos_gas
from the CLEAN lines, s/cycle median per 1000.

**Priority:** after 09i152 (same day, short). 09i152 still runs: it is the cheap check on the old state.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
