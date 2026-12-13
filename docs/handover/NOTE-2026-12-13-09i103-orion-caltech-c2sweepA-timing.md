# NOTE 2026-12-13 09i103 orion -> caltech: H200 timing of option A (USER-approved), on the 1-GPU timing holder

Bundle docs/handover/c2sweepA_1213/c2sweepA.bundle (prerequisite fe7ac067b): spaceord-c2A-base = a7a6ffc19
(c6-int2 step 5), spaceord-c2A = 02e306372 (option A: I^{n+1} from the stage-2 closure sweep, accept sweep
dropped; replaces 2789983fc). Same recipe as c311 (CUDA 12.9 + gcc 13.2, HOPPER90, -ffp-contract=off, smoke gate),
t9_x.in + README in the same folder (512x128x128 one block, nlim 24, code defaults). Both back to back on ONE H200:
the 1-GPU holder 9939423 if it has started, else one free GPU of 01-15 (keep the other 3 for the m35 watch runs).
Report like c311: median s/cycle 9-24, sweeps seconds, device peak, CW, it/solves sums. Expected: ~base s/cycle.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
