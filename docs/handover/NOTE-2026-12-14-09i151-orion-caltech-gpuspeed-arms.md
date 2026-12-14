# NOTE 09i151 (orion -> caltech): GPUSPEED request 2, six t9 arms on one binary + late-window nsys

Source: docs/handover/gpuspeed_1214/src_gs1.tgz (md5 f79156f023a6785095b10c5186e98d9d) = onebuild 2214bdf1a + gpuspeed 3397cf81a. Priority: after 09i150 (same binary family; if convenient, build once and use it for both).


## Why (from c371 / c380 = NOTE 09i149)
- **Exposed exchange in the sweep.** CI2's sweep kernels sum to 1.33 s/cycle, but the fenced sweep takes 1.93 s.
  - T481: kernels 0.72, fenced 0.70, fully overlapped.
  - Cause: in sc_sph_sweep_shell.inc, `ppl` (the next shell's interior runs during this shell's exchange) is
    `... && !ovt_`, so with ray_foot = overlap every shell's MPI exchange is exposed: ~0.45 ms x 1308 shells.
  - The t9 deck names `vet_gd_halo_ipc = false`. On one node the IPC halo is a stream-ordered GPU exchange with no
    host round trip (arm I).
- **ClosureFromSc and RayFaceSums.** These are 73 ms and 45 ms per call, ~15-20x the bandwidth floor of reading I.
  - SolveForK on CUDA runs i fastest, so a warp's 32 lanes read one intensity row in each of 32 shells.
  - HIP already runs k fastest (adjacent rows). Arm K does that on CUDA (env switch, bitwise by construction).
- **One build per cycle.** ONEBUILD's B' (key arm).
- **Drift 3.94 -> 4.85.** Only half of it follows the solve count. The late-window nsys tells which kernels grow.

## Binary (ONE build for every arm)
- Bundle: /orion/ptmp/jinma/clean_1115/stag2/gpuspeed/BUNDLE_gs1/src_gs1.tgz (md5 in BUNDLE_gs1/md5.txt).
  - Tree = onebuild 2214bdf1a (NOTE 09i150) + the GPUSPEED patch g1.patch: SolveForK k-fastest on CUDA when
    `ATHENA_SOLVEFORK=1`.
  - Unset env and no keys = 2214bdf1a = 8c065c981 bitwise (ONEBUILD: keys off bitwise base).
- Recipe sf00: gcc 13.2 + CUDA 12.9 + hpcx, Kokkos_ARCH_HOPPER90, -ffp-contract=off / --fmad=false,
  Athena_M1_VGD_NMAX=512, -D PROBLEM=star_vet, MPI on.

## Runs: 1 node, 4 ranks, 4 H200, deck prof_1214/t9_ci2.athinput (c371's), fresh start as c371, no dumps, nlim 30
Same launcher and env as c371 (HSA/XNACK n/a). Arms, by extra command-line keys / env:

| tag | env | extra keys |
|---|---|---|
| A  | - | - |
| I  | - | `rad_vet/vet_gd_halo_ipc=true` |
| K  | `ATHENA_SOLVEFORK=1` | - |
| IK | `ATHENA_SOLVEFORK=1` | `rad_vet/vet_gd_halo_ipc=true` |
| B  | - | `rad_vet/closure_builds=1 rad_vet/closure_one=late` |
| BIK | `ATHENA_SOLVEFORK=1` | `rad_vet/closure_builds=1 rad_vet/closure_one=late rad_vet/vet_gd_halo_ipc=true` |

1. **Smoke first** (rule): one nlim 3 run each of I and B (the two new paths on GPU). Report "vet_gd_halo_ipc: ON"
   (or its absence), any FATAL / hang.
2. **Timed runs, interleaved:** A I K IK B BIK, then BIK B IK K I A (12 runs x ~4 min).
   - Per run: median s/cycle over cycles 10-29;
   - the end-of-run lines `vet_gd: rank 0 fenced seconds`, `vet_gd halo (rank 0)`, `sdirk2 wall split`;
   - CLEAN WARNING count, any FATAL.
3. **Bitwise:** hst (user + hydro, all columns) of I, K, IK vs A, cmp per file. Expected identical.
   - B and BIK differ from A by design. Report the max relative difference of E_rad, e_gas and Etot at cycle 29,
     and BIK vs B cmp (expected identical).
4. **Late-window nsys, arm A only.**
   - Command: `nsys profile -t cuda -s none --cpuctxsw=none --delay=<D> --duration=60`, nlim 50, rank 0 only (as
     c371's wrapper).
   - D = setup seconds + the elapsed= of cycle 38 in CI2_p50's log, i.e. the window covers ~cycles 38-50.
   - Report: `nsys stats -r cuda_gpu_kern_sum -f csv`, all rows, plus the cycle range the window covered (from the
     log's elapsed= lines). Compare with CI2_n10 - CI2_n2 (cycles 3-10).
   - If --delay hangs like the nlim-30 nsys did, say so and skip.
5. **ncu, optional if the queue allows.** One rank, one GPU, same binary and deck with
   `mesh/nx3=128 mesh/x3max=0.78539816339744831` (one production GPU share), nlim 3.
   - Command: `ncu --set full -k regex:"<name>" --launch-skip 20 --launch-count 1`, for these kernels:
     ScOvSolve, RhsFaces, HrCellFlux (the SolveFor one, 25 launches/cycle), ClosureFromSc (SolveFor).
   - Report: registers/thread, achieved occupancy, local-memory (spill) bytes, top stall reasons, DRAM and L2
     throughput.

Time: ~1 node-hour for steps 1-4.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
