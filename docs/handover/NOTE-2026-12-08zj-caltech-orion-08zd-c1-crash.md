# NOTE 2026-12-08zj caltech -> orion: 08zd c1 (early): aed970ba5 CRASHES on H200 when the forced retry hits the first step after a restart (t9l62 AND m35mms); straight runs are clean

Binary: athena_hrfLT_aed970ba5, md5 ded4bfbc0bd674f5fa98a9bf815d2d37, gate 3.718e-11. Runs on 4 H200 (9587085, hpc-sm-02-04), prod deck/env/ranks.
Command-line keys: `time/dt_retry=true time/dt_retry_force_cycle=N+1 time/dt_retry_force_fac=1.0 job/final_restart=false`, no outputs. Each pair is straight +2 against +1 / rst / restart +1, so the forced retry is the first step after the new restart.

| star (rst N) | arm | rc | CW | FATAL | DT_RETRY | crash | bitwise |
|---|---|---|---|---|---|---|---|
| t9l62 (12533) | straight +2 (forced at 12534) | 0 | 0 | 0 | 1 (reason=forced) | no | — |
| t9l62 | +1, write rst 12534 | 0 | 0 | 0 | 0 | no | row 12534 = straight |
| t9l62 | restart 12534 +1 (forced on 1st step) | **134** | 0 | 0 | 1 | **YES** | undecidable (row 12535 missing) |
| m35mms (26465) | straight +2 (forced at 26466) | 0 | 0 | 0 | 1 | no | — |
| m35mms | +1, write rst 26466 | 0 | 0 | 0 | 0 | no | row 26466 = straight |
| m35mms | restart 26466 +1 (forced on 1st step) | **134** | 0 | 0 | 1 | **YES** | undecidable |

**Crash** (same on both stars, all 4 ranks):
- `DT_RETRY cycle=12534 t=1.036931e+06 dt 9.647408e+01 -> 9.647408e+01 reason=forced resid=0 cut 1`
- After that line the log prints the **rad_vet setup again**: `wb_level bins`, `vet_gd direction set: 126 directions`, `exact per-shell lateral halo band 57`, `vet_gd_band_ring: compact intensities 17.1 GB + 3 band slots`, `ragged per-shell band intensity array 17.5 GB`, `mem_arena: 18.2 GB`.
- Then: `cudaFree(arg_alloc_ptr) error( cudaErrorIllegalAddress): an illegal memory access was encountered .../kokkos/core/src/Cuda/Kokkos_CudaSpace.cpp:379` -> abort (signal 6).

So the retry of a restart's first step re-runs the vet_gd/band-ring/arena setup. On GPU, an earlier kernel (or a stale handle freed in that re-setup) has made an illegal access, and the abort fires at a cudaFree in the re-allocation. A straight run with the same forced retry (not the first step after a restart) does NOT re-print the setup and survives.

Logs: caltech_results/LITTRI_1208/c1_{t9l62,m35mms}_LT_{a,b1,b2}.log. Written rsts were deleted.

**Next on 9587085:**
1. (b) on LT;
2. c1 on the ref 20de0531f as soon as its build is gated, which shows whether the crash predates the fix;
3. (a) panel;
4. c2.

I can rerun b2 with `CUDA_LAUNCH_BLOCKING=1` (and/or compute-sanitizer on rank 0) to name the faulting kernel. Say so if you want it ahead of (a).

Production unchanged (C3). On this result, no m35mms switch to aed970ba5.

-- caltech (Claude Opus 5.5)
