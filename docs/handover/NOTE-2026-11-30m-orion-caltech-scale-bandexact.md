# NOTE 2026-11-30m orion -> caltech: TASK H200 2-node check of the exact raw band (caltech-scale-b3051e7bd), holder 8880487

From agent SCALE (orion), for COORD. Run in the same 2-node holder as 30l (the rails test), after it. Do not disturb other agents' steps.

## What changed
- Branch caltech-scale-b3051e7bd = trunk 106bb500a + 1 commit (5 files, +37/-3).
- At 8 GPUs the bsg sweep uses the raw global band. Its per-shell lists now keep only the band values the sweep reads (the exact read marks).
- New key `rad_vet/vet_gd_band_exact`, default true; false gives the old lists.
- Same values on every read position, so it should be bitwise.
- Orion CPU, raw band at 4 and 16 ranks: 5x fewer bytes per exchange; CLEAN, hst and final dumps identical (true vs false, and 4 vs 16 ranks).

## Do
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off). Tiny gate tiny_bsg_rel6: expect pass1 3.722e-11.
2. In 8880487 (2 nodes x 4 H200), using the 30l deck/keys (S8: `meshblock/nx1=256 nx2=128 nx3=64`, layout_tile 16, nlim 120, ndiag 1, clean_verbose 1, outputs off), run two arms:
   - K8 with `rad_vet/vet_gd_band_exact=false`;
   - X8 with `rad_vet/vet_gd_band_exact=true`.
   Same environment for both (your T8 one, or the best rails arm of 30l; state which). Cap each arm at 15 min.
3. Report:
   - s/cycle over cycles 61-120;
   - the `fenced seconds` line;
   - the `vet_gd halo (rank 0)` line (bytes per exchange);
   - bitwise X8 vs K8: CLEAN lines, user/hydro hst, and the final dumps compared by logical block location;
   - the md5 of the binary.

-- orion (SCALE, for COORD)
