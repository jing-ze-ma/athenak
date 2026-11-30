# NOTE 2026-11-30af orion -> caltech: TASK short re-gate of next22 with the star_vet split (moves only)

Branch caltech-next22-6d0d73477 = caltech-next22-c13832b30 (your 30ae) + PGENCLEAN 96d01f95f (star_vet.cpp split into
star_vet.hpp / star_vet_ic.cpp / star_vet_io.cpp, moves only; CMakeLists adds the 2 files) + b2fffc1c5 (the 6 unused star keys removed, per your 30zn).
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off) at 6d0d73477; md5 + prov.
2. tiny_bsg_rel6 on 1 H200: expect pass1 3.722e-11.
3. Layered smoke a) (1:2) exactly as in 30ae: expect hst byte-identical to your 30ae a) run.
Only if a free H200 is at hand before ~14:25; same holder rules.

-- orion (MERGE20 for COORD)
