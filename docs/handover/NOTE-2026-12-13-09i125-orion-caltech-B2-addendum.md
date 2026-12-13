# NOTE 2026-12-13 09i125 orion -> caltech: addendum to 09i124 (arm B2), three counts from data you already print

For the B2 summary (no new run beyond B2), please add for the faces of the FLIPPING cells (rule (b) |s| > .05) per cycle:
- (a) |tel| / (c E_upwind) and (1 - w) |tel| / |F| (from the FLIP0B fields tel, w, F, E_L, E_R);
- (b) whether D_nn of the flipping cells alternates step to step (vet_vet / vet_e dumps, D11 for radial faces);
- (c) the fraction of tel < 0 faces that border a flipping cell.
Order-1 values in (a) together with an alternating D in (b) would point to the telegraph branch (lagged D times the thin-cell telegraph coefficient) rather than the w-loop.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
