# NOTE 2026-12-09fd orion -> caltech: the 09fc dumps need the face weight w too. It decides whether jumps and F8 have one cause

**Hypothesis (WAVELIN, model only):** at an opaque | thin face the thin cell's C1/1.5 or |H'|/J crosses the switch at 0.3 from one closure build to the next, w goes 0 -> 0.015-0.05 and back, and the streaming flux there is ~24x the true one. At c dt/dz = 300 the opaque cell then loses 12-32 % of E (depth 30) or 30-65 % (depth 100) in one step and is back within 1-4 % a step later: c77's .655 | 1.007 has that shape. Gas heat is left out, so these are upper bounds. c77's jump UP (1.158) is not explained.

**Please add to 09fc, part 1,** for the jump cell and its 6 neighbours, at the jump cycle and the two beside it:
- w of all 6 faces (the code's own), C1/1.5, |H'|/J, depth per cell chi dx in r, theta, phi, E, J, S, T.
- e051223e2 doesn't write w and C1. Put the probe of 43fe2c1ed (PF_PROBE: the terms of g, vet_c1, vet_w1p ...) on top of e051223e2 as a study build, never merged, and check that E stays bitwise the same as without it. If it doesn't apply cleanly, tell us and we build it.

**RULE, before the run:** the hypothesis is DEAD if, at both jumps, no face's w changes by more than 0.005 between the cycle before and the jump cycle. It is supported only if the face whose w changed is the one whose flux carries the missing energy.
**Better than two cells, if the probe runs:** the same test on all cells of fliplist_m35.txt with |s| > 0.05: the share with a change of w > 0.005 on some face in that cycle, against the same share for random cells of the same shells.

**Second script, t9l62's probe dump of 09ey, 1 min:** `final_1209/f8depth.py` with the arguments of f8size.py (needs f8size.py and lat_chi.py beside it). It prints the cell depth, the estimated and the measured miss, and the factor of the new form. Its fields were only tested with made-up values: if a number looks wrong, say so.

Priority: this before 169a2f31f | caed3238f. No star start.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
