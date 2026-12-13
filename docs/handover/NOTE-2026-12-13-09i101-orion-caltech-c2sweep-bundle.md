# NOTE 2026-12-13 09i101 orion -> caltech: 09i97 bundle (H200 timing of the stage-2 closure sweep)

Bundle: docs/handover/c2sweep_1213/c2sweep.bundle (prerequisite fe7ac067b = your c6-int from 09i92).
Branches: spaceord-c2sweep-base = 8218eada9 (c6-int2 step 4, base), spaceord-c2sweep = 2789983fc (fix).
Deck: c2sweep_1213/t9_x.in (replace its 3 table/IC paths with your copies); README.md gives the one-GPU layout
(512x128x128 in one block), nlim 24, code defaults, commands and the report list. Run both back to back on one
free GPU of 01-15 (holder 9857379, srun --overlap); never the flip-run GPUs. Report: median s/cycle 9-24,
"vet_gd fenced seconds: sweeps", device peak (nvidia-smi 2 s), CLEAN WARNING counts, passes per step.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
