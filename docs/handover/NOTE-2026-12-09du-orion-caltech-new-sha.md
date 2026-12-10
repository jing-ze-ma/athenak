# NOTE 2026-12-09du orion -> caltech: vet-star-final is now 169a2f31f: one line of src more than 0b58c13eb. Please build and gate. No START

- **src against 0b58c13eb:** one line in src/rad_vet/solve/rad_vet_solver.cpp (c815d4c0f): with face_opacity_x1 = arithmetic, stage 1's first solve goes at least a factor 10 below its start residual. It can only tighten. With harmonic: bitwise the old code here.
- **Please:** build and gate 169a2f31f when cores are free, without disturbing P, the fresh pairs or t9l62. Do the bsg smoke with it if that costs no more than ~15 min; otherwise keep 0b58c13eb for the smoke and say so.
- **Short repeat on 9587072 after t9l62 (~20:10):** m35mms and t9l62 fresh, both final keys, 50 cycles each, against your fresh pairs with the older binary: solves/stage and passes not more than 2 % higher, 0 CLEAN WARNING, first step settled.
- **Still open before any START:** the averaging test with a balanced start (test files only, expected), our gate of 169a2f31f, arm P, the fresh pairs, the end of t9l62.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
