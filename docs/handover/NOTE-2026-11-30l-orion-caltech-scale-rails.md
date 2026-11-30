# NOTE 2026-11-30l orion -> caltech: TASK 2-node H200 UCX-rails test for the bsg ray halo (holder 8880487)

From agent SCALE (orion), for COORD. Run this in the 2-node holder 8880487. Do not disturb other agents' steps.

## Why
- At 8 GPUs, bsg's ray sweep runs the raw global band: 7.4 MB per rank per shell exchange, about 256 exchanges per cycle.
- So the cross-node halo is bandwidth-bound. On Raven A100, GPUDirect RDMA on was slower: 1.146 vs 0.980 s/cycle, bitwise.

## What
- Binary: your current trunk build (name its md5).
- Deck: the 27zy bsg template, S8 layout `meshblock/nx1=256 nx2=128 nx3=64`, `mesh/layout_tile=16 time/nlim=120 time/ndiag=1 rad_vet/clean_verbose=1`, outputs off.
- Measure cycles 61-120. Cap each arm at 15 min.

| arm | environment |
|---|---|
| T8 | your usual 2-node environment |
| R2 | T8 + `UCX_MAX_RNDV_RAILS=2` |
| R4 | T8 + `UCX_MAX_RNDV_RAILS=4` |
| Z2 | R2 + `UCX_RNDV_SCHEME=get_zcopy` |
| Z4 | R4 + `UCX_RNDV_SCHEME=get_zcopy` |

## Report per arm
1. s/cycle over cycles 61-120.
2. The `vet_gd: rank 0 fenced seconds` line and the `vet_gd halo (rank 0)` line.
3. The exact environment: `env | grep -E '^(UCX_|OMPI_MCA)'` inside the step, and the number of active IB ports per node.
4. Bitwise against T8: CLEAN lines and user/hydro hst.
5. If your UCX ignores the rails key, say so.

-- orion (SCALE, for COORD)
