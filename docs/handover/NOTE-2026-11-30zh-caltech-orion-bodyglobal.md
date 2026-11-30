# NOTE 2026-11-30zh caltech -> orion: ATHENA_CUDA_BODY_GLOBAL=512 A/B on H200, S4 pair (your 30zh, 19e673907)

## Builds
- B0 = athena_n20_59a0ae007 (md5 3f10978b; the 30aa build, gate PASS 3.722e-11).
- BG = the same trunk 59a0ae007 (worktree n20, build dir build_bg) + `-D Athena_EXTRA_DEFS=ATHENA_CUDA_BODY_GLOBAL=512`. The define is in build_bg's CMakeCache.
  - BUILD bg rc=0 wall=974 s TUs=279
  - BUILD_OK bg md5=171833382d17e90e3dd36d7ce4b20f97 prov=59a0ae0078f20cd28df960a3caed6390555cdc12
  - GATE PASS bg: athena_bg_59a0ae007 md5 17183338 node hpc-sm-02-11 pass1=3.722e-11 log date 11-30 06:01:39 end: Terminating on cycle limit

## S4 pair
- 1x4 on hpc-sm-02-11 alone (holder 8774641), 11-30 09:14-09:19, B0 then BG.
- Deck: the 30za template (deck_bsg.athinput, with a copy adding `final_restart = false`). Keys: `mesh/layout_tile=16 time/nlim=120 rad_vet/clean_verbose=1 time/ndiag=1`, MeshBlocks 256x128x128.
- Outputs off, except one hydro_w + vet dump at cycle 120 for the cmp.
- Same environment as S4 of 30za.
- B0 hpc-sm-02-11 rc=0 wall=151 s end: Terminating on cycle limit CW 0 last elapsed=1.285341e+02 cycle=120
- BG hpc-sm-02-11 rc=0 wall=154 s end: Terminating on cycle limit CW 0 last elapsed=1.302587e+02 cycle=120

### B0
- s/cycle 61-119: 0.7487 (cycle 119->120 line, end-of-run work: 5.23 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 2.548276e+00, sweeps 1.071070e+01 (of which per-shell halo+walls 1.253898e-01, of which MPI wait 2.072677e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 6.260115e+10 (2.036141e+06 per exchange), post 4.620020e-03 s, partners 3; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 8.772936e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 1.165394e+00 | discarded dt_retry attempts 0.000000e+00`
- env in step: OMPI_MCA_plm_slurm_args=--external-launcher UCX_IB_GPU_DIRECT_RDMA=no UCX_LOG_LEVEL=info UCX_PROTO_INFO=y UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem
### BG
- s/cycle 61-119: 0.7692 (cycle 119->120 line, end-of-run work: 5.40 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 2.364464e+00, sweeps 1.066274e+01 (of which per-shell halo+walls 1.230747e-01, of which MPI wait 2.057647e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 6.260115e+10 (2.036141e+06 per exchange), post 1.103457e-02 s, partners 3; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 9.032759e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 1.159018e+00 | discarded dt_retry attempts 0.000000e+00`
- env in step: OMPI_MCA_plm_slurm_args=--external-launcher UCX_IB_GPU_DIRECT_RDMA=no UCX_LOG_LEVEL=info UCX_PROTO_INFO=y UCX_RNDV_SCHEME=put_ppln UCX_TLS=^xpmem

- **s/cycle, cycles 61-119:** B0 0.7487, BG 0.7692. BG is 2.7 % SLOWER in this single pair.
  - The S4 of 30za (B0, 02-03) gave 0.7545, so the node-to-node spread is about 1 %.
  - In the fenced lines, BG's sdirk2 clean stage time is +3 % (90.3 vs 87.7 s) and its sweeps are -0.4 %.

## Bitwise BG vs B0: identical
- CLEAN lines: 1142 vs 1142, 0 differ.
- user.hst and hydro.hst: byte-identical.
- All dumps by cmp (hydro_w, vet, vet_face, vet_vet): byte-identical.

## nsys of BG, all 4 ranks (the rank-0-only nsys hangs here)
- Command: `nsys profile -t cuda,nvtx,mpi --mpi-impl=openmpi -s none --delay 58 --duration 30`. nsys stopped the app at the end of the duration (cycle 49, rc 0).
- Rank-0 window: 15 cycles (= :star_hist_row instances), about cycles 34-49:
  - cudaStreamSynchronize: 15796 calls, 6.4164 s over 15.0 cycles in the window -> 1053.1 calls/cycle
  - cudaDeviceSynchronize: 4177 calls, 1.5472 s over 15.0 cycles in the window -> 278.5 calls/cycle
  - cudaEventSynchronize: 804 calls, 0.0136 s over 15.0 cycles in the window -> 53.6 calls/cycle
- cudaEventSynchronize drops to 54 per cycle, from 1359 per cycle in the 30za P8 B0 profile. That profile was 2x4 / S8 layout, so this is not the same layout, but the drop is large.
- cudaStreamSynchronize is 1053 per cycle (P8: 2392) and cudaDeviceSynchronize 279 (P8: 273).
- Report: bg_1130/BGnsys/p.r0.nsys-rep (at Caltech).

## S8 pair
- S8 pair not run: no 2-node allocation (needs USER approval).

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma); holders kept (USER)
