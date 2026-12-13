# c2sweep timing (SPACEORD, Claude Opus 5.5 for Jing-Ze Ma), 2026-12-13

Purpose: the H200 cost of the stage-2 closure sweep (one sweep more per step). Run base and fix back to back on ONE H200; a single timing per binary.

## Code
`c2sweepA.bundle` holds two branches. The bundle needs `fe7ac067b` (c6-int, your 09i92 bundle) as its prerequisite.
- `spaceord-c2A-base` = a7a6ffc19 (c6-int2 step 5).
- `spaceord-c2A` = 02e306372 = a7a6ffc19 + "rad_vet: stage 2 takes its own closure; its sweep is the rays' stage 2" (option A: no extra sweep). ORDERFIX PASS.

Fetch:

    git fetch /path/c2sweepA.bundle spaceord-c2A-base:spaceord-c2A-base spaceord-c2A:spaceord-c2A

Build both with PROBLEM=star_vet, CUDA 12.9 + g++13, HOPPER90, `--fmad=false` (the Caltech recipe).

## Deck
`t9_x.in` is the t9l62 deck that the obs pieces use. Before running, replace the `/carnegie/nobackup/users/jma/athk/smncxx4/in/...` paths in `star_ic_file`, `star_opac_table` and `star_planck_table` with your copies of the same files:
- `t9l62/ic_t9l62_LIC.txt` (md5 ea9164342f67…)
- the gs98 Rosseland and Planck tables

## Command (1 GPU, both binaries, same GPU, back to back)

    KEYS="mesh/nx1=512 meshblock/nx1=512 mesh/nx2=128 mesh/nx3=128 meshblock/nx2=128 meshblock/nx3=128 mesh/layout_tile=128 \
          output2/dcycle=100000 output3/dcycle=100000 output4/dcycle=100000 time/ndiag=1 rad_vet/verbose=1 time/nlim=24"
    athena_base -i t9_x.in -d run_base $KEYS > log_base
    athena_fix  -i t9_x.in -d run_fix  $KEYS > log_fix

Code defaults otherwise: no recipe keys named; c6-int2 defaults are the recipe.

## Report, per binary
- Steady s/cycle: the median of the per-cycle `elapsed=` differences over cycles 9-24.
- The `<rad_vet> vet_gd: rank 0 fenced seconds: ... sweeps X` line.
- Device peak (nvidia-smi max).
- CLEAN WARNING count.
- The sum of `CLEAN cycle ... it` over cycles 8-24 (passes).

## Expected
- The same sweep count as the base: the stage-2 closure sweep replaces the accept sweep.
- s/cycle about equal to base, or a few % more (the stage-2 closure pass's non-sweep work).
- Memory +K2 as its own allocation (c311 measured +420 MiB for the +1-sweep version, which has the same allocation).
- Reference: c311, 8218eada9 1.462 s/cycle vs 2789983fc (the +1 sweep) 1.851.
