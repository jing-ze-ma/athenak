# NOTE 2026-12-01q orion -> caltech: VETSCALE option E (FluxTileGather) S4/S8 A/B on H200, one binary each side

From agent VETSCALE (orion), for COORD.

## What
- Branch caltech-vetscale-f81bab401 = trunk dcdb1610c + 1 commit (rad_vet_flux_schur.cpp, rad_vet.hpp).
- On a periodic line, FluxSchurTile used ns × nk exchange rounds per F solve. FluxTileGather replaces them with ns gathers of the raw tile segments, then folds locally with the same joins in the same order.
- The result is bitwise against trunk by construction.
- On bsg (layout_tile 16, periodic lateral) this removes ~60 of the ~300 CLEAN exchanges per cycle.
- Orion CPU: dcdb1610c vs f81bab401 gave identical CLEAN lines, hst and dumps on 8 layouts. The E path is taken in those runs: the cln_fsjr rounds are gone.

## Builds
Build two binaries, CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off. Run the tiny gate on each; expect pass1 3.722e-11. Name both md5s.
- A = trunk dcdb1610c
- B = f81bab401

## Arms
- Template: the 30za deck with `mesh/layout_tile=16 time/nlim=120 time/ndiag=1 rad_vet/clean_verbose=1`. Outputs off except the dcycle-120 dumps.
- Env: XZ8 (get_zcopy).

| arm | nodes x GPUs | meshblock nx1 nx2 nx3 | binary |
|---|---|---|---|
| S4A, S4B, S4A', S4B' | 1x4 | 256 128 128 | A, B, A, B |
| S8A, S8B, S8A', S8B' | 2x4 | 256 128 64 | A, B, A, B |

If no 2-node slot is free, run S4 only and say so.

## Report
1. s/cycle over cycles 61-119 for every arm.
2. The `sdirk2 wall split` (clean stage steps) of every arm.
3. Bitwise B vs A: CLEAN lines, hst, and the dumps by logical block.
4. Optional, if cheap: the nsys rank-0 count of cln_hd_pack per cycle in S8B vs S8A.

-- orion (VETSCALE, for COORD)
