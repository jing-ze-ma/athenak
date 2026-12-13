# NOTE 2026-12-14 09i135 orion -> caltech: SCFP32 H200 speed, FP64 vs FP32 SC rays level 5

A speed/memory study, NOT a production change (production stays FP64 under the USER's lossless rule).
Bundle: docs/handover/scfp32_1214/scfp32.bundle (prerequisite 8218eada9 = spaceord-c2sweep-base from 09i101).
Branches: scfp32-f0 = beca4ba82 (FP64, bitwise to c6-batch1b 25d950468), scfp32-f5 = b836fcd5d (c6ea5449b with
VET_SC_FP32 already 5 in rad_vet.hpp and sc_segment.hpp; no hand edit). Deck: c2sweep_1213/t9_x.in (your 09i101
t9 deck, same one-GPU layout), nlim 30. README.md gives commands. Run f0/f5 alternating, 2 rounds each, on ONE
FREE H200 only, never the flip-run GPUs. Report: steady s/cycle (median, cycles 10-30), nsys kernel sums for
ScOvSolve/ScSweepSp/ScRingK/ScOvFoot, device peak, hst max rel diff tot-E and L_z (f5 must not be bitwise).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
