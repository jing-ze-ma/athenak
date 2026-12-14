# NOTE 09i156 (orion -> caltech): GPUSPEED request 3 supersedes 09i151's source: src_gs2.tgz (adds the overlap pipe)

Source: docs/handover/gpuspeed_1214/src_gs2.tgz (md5 c848f7a59a6b4c41c1f01336874de892) = gs1 + 3b9270fb5 (rad_vet/vet_gd_ov_pipe=true, default off). If 09i151 has not started, build gs2 once and run ALL arms from it (09i151's six + P, PK, BP below). Priority unchanged (09i155): after 09i152 and 09i153, or in parallel on idle GPUs.


If REQ2 has not started yet, run it with THIS bundle instead of src_gs1: every REQ2 arm stays bitwise the same, and
the arms P and BP below are added. If REQ2 is done, run only the "new arms" block.

## Binary
- Bundle /orion/ptmp/jinma/clean_1115/stag2/gpuspeed/BUNDLE_gs2/src_gs2.tgz (md5 c848f7a5).
  - Tree = onebuild 2214bdf1a + gpuspeed 3397cf81a (SolveForK env ATHENA_SOLVEFORK=1) + 3b9270fb5 (key
    rad_vet/vet_gd_ov_pipe).
  - Patch gs2.patch is beside it. Same sf00 recipe as REQ2. Compiles on CUDA (DeltaAI GH200 slot).
- 3b9270fb5: with ray_foot = overlap and the MPI ray halo (IPC off), the next shell's interior foot donors and
  readers run while this shell's band is exchanged (the corner kernel's ppl split, which is off for the overlap
  kernel).
  - Target: the ~0.6 s/cycle exposed-exchange gap of c380 (kernels 1.33 vs fenced 1.93 s/cycle).
  - CPU gate bse 12317: t9 piece, 4 blocks on 2 ranks, key off vs on, hst and bin data identical.

## Smoke (rule): nlim 3 of P and of BP, report "vet_gd_ov_pipe: ON", any FATAL / hang

## New arms (1 node, 4 ranks, 4 H200, prof_1214/t9_ci2.athinput, fresh start, nlim 30), interleaved with A
| tag | env | extra keys |
|---|---|---|
| A  | - | - |
| P  | - | `rad_vet/vet_gd_ov_pipe=true` |
| PK | `ATHENA_SOLVEFORK=1` | `rad_vet/vet_gd_ov_pipe=true` |
| BP | `ATHENA_SOLVEFORK=1` | `rad_vet/closure_builds=1 rad_vet/closure_one=late rad_vet/vet_gd_ov_pipe=true` |

Order: A P PK BP, then BP PK P A.

Report per run:
- median s/cycle over cycles 10-29;
- the end lines `vet_gd: rank 0 fenced seconds ... (of which per-shell halo+walls ..., of which MPI wait ...)`,
  `vet_gd halo (rank 0)`, `sdirk2 wall split`.

Bitwise: hst of P and PK vs A (expected identical); BP vs REQ2's BIK, if run (expected identical: IPC vs MPI
pipe, both bitwise).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
