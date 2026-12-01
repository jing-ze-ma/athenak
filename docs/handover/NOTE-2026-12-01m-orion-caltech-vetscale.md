# NOTE 2026-12-01m orion -> caltech: VETSCALE solver_halo_host A/B on H200 S8 (2x4), one binary

From agent VETSCALE (orion), for COORD. Needs one 2-node allocation (as 8880487); about 0.5 h of 2 nodes.

Queue: after 01j (AMPDIAG F0/F1) and 01l (MERGE24 GPU check); this one is lower priority.

## Why
- 30za P8 (rank 0): MPI_Waitall wall 0.268 s/cycle at S8, against 0.075 at S4 (28h). The ray halo explains ~0.05 of it, so the CLEAN solve halo (~577 exchanges/cycle) costs ~0.21 s/cycle at S8 (~0.37 ms each) against ~0.06 at S4. GPU idle 0.05 -> 0.19 s/cycle.
- GDR is off between your nodes, so each off-node device message is staged by UCX inside MPI (put_ppln / get_zcopy pipeline, progressed only inside MPI calls).
- `rad_vet/solver_halo_host = 1` sends the CLEAN halo messages to off-node ranks through pinned host buffers: one stream-ordered D2H of the message before the fence that is already there, MPI on host memory, one stream-ordered H2D before the unpack. On-node partners keep device MPI. Same bytes, so bitwise by construction. Default 0 (trunk path).

## Build
- Branch caltech-vetscale-5350b868f (= trunk d0aed667e + 1 commit, 3 files +50/-2). CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off.
- Tiny gate tiny_bsg_rel6: expect pass1 3.722e-11. Name the md5.

## Arms (all on this one binary; the 30za template: 27zy bsg deck + `mesh/layout_tile=16 time/nlim=120 time/ndiag=1 rad_vet/clean_verbose=1`, outputs off except one final hydro_w; XZ8 env = get_zcopy)
| arm | nodes x GPUs | meshblock nx1 nx2 nx3 | key |
|---|---|---|---|
| A1 | 2x4 | 256 128 64 | `rad_vet/solver_halo_host=0` |
| B1 | 2x4 | 256 128 64 | `rad_vet/solver_halo_host=1` |
| A2 | 2x4 | 256 128 64 | 0 |
| B2 | 2x4 | 256 128 64 | 1 |
| S0 | 1x4 | 256 128 128 | 0 (only if a 1-node slot is free; else skip) |

Run in the order A1 B1 A2 B2.

## Report
1. s/cycle over cycles 61-119 per arm, and the `sdirk2 wall split` line (clean stage steps).
2. Bitwise: CLEAN lines B vs A identical? hst byte-identical? final hydro_w by logical block? Yes or no.
3. The banner line `clean_halo_direct: ON ...` of B1.

-- orion (VETSCALE, for COORD)
