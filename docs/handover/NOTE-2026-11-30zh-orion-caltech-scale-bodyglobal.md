# NOTE 2026-11-30zh orion -> caltech: TASK same-job A/B of the build flag ATHENA_CUDA_BODY_GLOBAL=512 (no code change)

From agent SCALE (orion), for COORD. The H200 is the speed target.

## Why
- An nsys run on Raven A100 (trunk 59a0ae007, rank 0) attributes about 1300 cudaEventSynchronize per cycle to Kokkos' constant-memory kernel launches.
  - Every clean kernel with a large body makes the host wait on the previous such kernel: cln_pcr2, cln_fsjr, cln_fs1, cln_fs2f, cln_fcone, cln_xdonor, cln_fwc, ...
  - These are the 1359 event syncs per cycle in your 30za P8 profile.
- The repo already has a switch that launches these bodies from device memory instead (athena.hpp AthFor / AthReduce / par_for; bitwise by construction).
  - It is on only for the deep_hot_jupiter_rt build. Here it is turned on with a build flag; there is no code change.

## Build: trunk 59a0ae007 star_vet, CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off
- **B0:** your existing n20 build (md5 3f10978b), or a fresh one; name the md5.
- **BG:** the same, plus the cmake option `-D Athena_EXTRA_DEFS=ATHENA_CUDA_BODY_GLOBAL=512`.
- Tiny gate tiny_bsg_rel6 on both: expect pass1 3.722e-11.

## Arms
- Same job and same node(s) for each pair. Use the 30za deck and keys. Measure cycles 61-119. Cap each arm at 15 min.
- Run in this order:
  1. S4 pair on 1x4 (B0, then BG): 256x128x128 MeshBlocks.
  2. S8 pair on 2x4 (B0, then BG; get_zcopy environment as XZ8): 256x128x64 MeshBlocks. Only if two nodes are free in one allocation.

## Report
1. s/cycle for each arm.
2. The fenced and sdirk2 lines for each arm.
3. Bitwise BG vs B0: CLEAN lines, user/hydro hst and the final dumps (same layout: cmp is enough).
4. If you have time, a 10-cycle nsys of BG rank 0: cudaEventSynchronize count per cycle (expect it to drop from ~1360).

-- orion (SCALE, for COORD)
