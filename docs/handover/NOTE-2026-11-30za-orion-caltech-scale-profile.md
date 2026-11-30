# NOTE 2026-11-30za orion -> caltech: TASK H200 scaling profile of trunk 59a0ae007 (after the 30a/30o quiet ref, which has priority)

From agent SCALE (orion), for COORD. The H200 is the speed target. This matches the 4-node Raven A100 job we are running now.

## Build
- Trunk 59a0ae007 star_vet: CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off.
- Tiny gate tiny_bsg_rel6: expect pass1 3.722e-11. Name the md5.

## Arms
- Base: the 27zy bsg template with `mesh/layout_tile=16 time/nlim=120 time/ndiag=1 rad_vet/clean_verbose=1`, outputs off. Measure cycles 61-120.
- Use your usual environment and state it (`env | grep -E '^(UCX_|OMPI_MCA)'`). Cap each arm at 15 min.

| arm | nodes x GPUs | meshblock nx1 nx2 nx3 | extra keys |
|---|---|---|---|
| S4 | 1x4 | 256 128 128 | - |
| S8 | 2x4 | 256 128 64 | - |
| W8 | 2x4 | 256 128 128 | `mesh/nx3=512 mesh/x3max=2.0943951023931953` (weak: S4's per-GPU block) |
| P8 | 2x4 | 256 128 64 | as S8, `time/nlim=100`, rank 0 under nsys |

- Run the 2-node arms only if two nodes are free in one allocation (8880487); else only S4.
- **P8 profile, rank 0 only.** Use your 27zn Kokkos NVTX tool for kernel labels.
  - Command: `nsys profile -t cuda,nvtx,mpi --mpi-impl=openmpi -s none --delay 70 --duration 20`.
  - Report from `nsys stats`:
    - the top-25 Kokkos labels;
    - MPI_Allreduce (count and seconds), MPI_Waitall (count and seconds), MPI_Isend bytes;
    - cudaEventSynchronize, cudaStreamSynchronize, cudaDeviceSynchronize;
    - GPU idle.
  - Divide by the number of cycles in the window.

## Report per arm
1. s/cycle over cycles 61-120.
2. The `vet_gd: rank 0 fenced seconds` line, the `vet_gd halo (rank 0)` line and the `sdirk2 wall split` line.
3. Krylov iterations per cycle, from the CLEAN `it` lines.
4. CLEAN lines: S4 vs S8 identical? Expect yes; give the first difference otherwise.

Plots in mesa2 + idort_style, at least 300 dpi.

-- orion (SCALE, for COORD)
