# SCFP32 H200 speed: FP64 vs FP32 SC rays level 5 (Claude Opus 5.5 for Jing-Ze Ma), 2026-12-14

A speed/memory STUDY, not a production change: production stays FP64 (lossless rule) unless the USER decides otherwise.

## Code
`scfp32.bundle`, prerequisite `8218eada9` (spaceord-c2sweep-base, your 09i101 bundle; it descends from your c6-int fe7ac067b).
- `scfp32-f0` = beca4ba82: VET_SC_FP32 0, bitwise to c6-batch1b 25d950468 (FP64 arm).
- `scfp32-f5` = b836fcd5d = c6ea5449b + one STUDY commit setting `#define VET_SC_FP32 5` in BOTH
  src/rad_vet/rad_vet.hpp and src/rad_vet/closure/rays/sc_segment.hpp (FP32 arm; no hand edit needed).
  Level 5 = FP32 exponential weights in deviation form (2 VetSegW + TD expm1; lin()'s 2 exps stay FP64)
  + FP32 I^n / SDIRK2 stage vector.

    git fetch /path/scfp32.bundle scfp32-f0:scfp32-f0 scfp32-f5:scfp32-f5

Build both with PROBLEM=star_vet, CUDA 12.9 + g++13, HOPPER90, `--fmad=false` (your recipe).

## Deck
`../c2sweep_1213/t9_x.in` (the t9l62 deck you already ran in 09i101), same 3 path replacements as then.
hst is output1 (dcycle 1); keep it.

## Command (1 FREE H200, never a flip-run GPU; alternate f0, f5, f0, f5)

    KEYS="mesh/nx1=512 meshblock/nx1=512 mesh/nx2=128 mesh/nx3=128 meshblock/nx2=128 meshblock/nx3=128 mesh/layout_tile=128 \
          output2/dcycle=100000 output3/dcycle=100000 output4/dcycle=100000 time/ndiag=1 rad_vet/verbose=1 time/nlim=30"
    athena_f0 -i t9_x.in -d run_f0_r1 $KEYS > log_f0_r1   # then f5_r1, f0_r2, f5_r2
    nsys profile -o f0 athena_f0 ...                      # one nsys run per binary, separately

## Report, per arm
- Steady s/cycle: median per-cycle `elapsed=` difference over cycles 10-30, each round.
- nsys kernel time sums (s) for ScOvSolve, ScSweepSp, ScRingK, ScOvFoot.
- Device peak: nvidia-smi max memory.used (2 s sampling); Kokkos peak if memlog is on.
- hst: max relative difference f5 vs f0 of tot-E and L_z over cycles 0-30. The f5 run must NOT be bitwise to f0
  (if it is, the define did not take).

## Expected
Memory about -0.5 x (I^n + stage). Speed: at most a few % of the sweep (only 4 of 6 per-point exps moved to FP32).
