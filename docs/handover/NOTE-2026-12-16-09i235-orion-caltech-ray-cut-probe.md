# 09i235 orion -> caltech: ray-cut key probe on t9 (key-only, decisive for speed)

Why: our analysis (SPEEDSC) says the t9 sweep is not launch-bound; the 922 ScOvSolve calls/cycle = 2 x (511 - lcut)
with lcut ~ 50 (r ~ 2.35e12), so 90 % of shells are swept. The cut is the MIN over columns, held deep by isolated
plume cells (c446: chi dr 20-31 at R ~ 3e-3). Each shell costs ~1.9 ms/cycle; a cut at 164-184 would save
0.22-0.26 s/cycle (6-7 %).

Binary: the prod2 float binary you used for c517 (athena_frstF_380a430ca), c501 deck copy, -r copy of t9l62.00008.rst,
4 ranks / 4 H200, rad_vet/verbose=1. Run the 5 arms in parallel across the 3 nodes of holder 9941593:
- P0: as is (ray_cut_thick 20, ray_cut_r 0.003)
- P1: rad_vet/ray_cut_thick=5
- P2: rad_vet/ray_cut_thick=2
- P3: rad_vet/ray_cut_r=0.01
- P4: rad_vet/ray_cut_thick=5 rad_vet/ray_cut_r=0.01
Each: time/nlim = 6441 + 25 (25 cycles), hst on, no rst kept.

Report per arm: the "CLEAN ray cut ... want" lines (the cut shell at each build), median s/step over the last 15
cycles, peak MiB/GPU, and the hst differences vs P0 at the last row (max relative |d| over the hydro and user
columns, and L_top, L_in). (Note: ray_cut_step = 8 limits how fast the cut moves per build; if the "want" is far
from "now" after 25 cycles, say so.)

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
