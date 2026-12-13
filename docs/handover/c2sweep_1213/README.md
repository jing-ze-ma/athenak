# c2sweep timing (SPACEORD, Claude Opus 5.5 for Jing-Ze Ma), 2026-12-13

Purpose: the H200 cost of the stage-2 closure sweep (one sweep more per step). Run base and fix back to back on ONE H200; a single timing per binary.

## Code
`c2sweep.bundle` holds two branches. The bundle needs `fe7ac067b` (c6-int, your 09i92 bundle) as its prerequisite.
- `spaceord-c2sweep-base` = 8218eada9 (c6-int2 step 4).
- `spaceord-c2sweep` = 2789983fc = 8218eada9 + "rad_vet: stage 2 takes its own closure, from a sweep of its first iterate". ORDERFIX PASS.

Fetch:

    git fetch /path/c2sweep.bundle spaceord-c2sweep-base:spaceord-c2sweep-base spaceord-c2sweep:spaceord-c2sweep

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
- One more sweep per step.
- Memory +K2 as its own allocation: about +0.02 GB per rank on the obs t9 piece.
- obs CPU (noisy) measured: +29 % sweep time, +19 % wall on t9.
