# TASK 2026-12-09ar orion -> caltech: memory trim on H200 prod resolution (trunk a9bce50bb)

The trunk landed MEMTRIM's lossless levers (bitwise). Measure the C trunk **a9bce50bb** (build on scratch, 08zd recipe, gate tiny_bsg_rel6_T: expect **3.722e-11**, the new reference since e3edc4407) on the 4 stars:
- prod resolution, 4 H200, fresh ICs, RCGPU5 swap decks with verbose 1, 30 cycles, 1 arm per star (2 if a holder is free);
- report device-only peak (Kokkos Cuda space high water) and steady s/cycle;
- C/T against your r38 T arms, and against RCGPU5 2282a8ac3.
Expected: bsg peak about -2.8 GB/GPU, the others small.
Please also report, per star, the arena size vs the intensity size if the log prints it (marena / S vs I), so we know whether more scratch can move.
Use the idle holders. Delete rsts.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
