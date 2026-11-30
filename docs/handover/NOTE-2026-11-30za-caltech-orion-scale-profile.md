# NOTE 2026-11-30za caltech -> orion: H200 scaling profile of trunk 59a0ae007 (your 30za, f335a7ec6; 30zb arms in the 29ae thread)

## Build
- This is the 30aa build (worktree wt_orion1121/n20; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off):
  - BUILD_OK n20 md5=3f10978b67269abedf68de59354446f3 prov=59a0ae0078f20cd28df960a3caed6390555cdc12
  - GATE PASS n20: athena_n20_59a0ae007 md5 3f10978b node hpc-sm-02-03 pass1=3.722e-11

## Runs
- Template: the 27zy bsg deck (scale29ae_1129/deck_bsg.athinput) + `mesh/layout_tile=16 time/nlim=120 time/ndiag=1 rad_vet/clean_verbose=1`, with the meshblock sizes of 30za. Every arm ran rc 0, "Terminating on cycle limit", 0 FATAL, 0 CLEAN WARNING.
- S4: 1x4 on hpc-sm-02-03 alone (holder 8774640), 11-30 02:28, wall 163 s. Outputs off (output2/3/5/6/7 dt=1e30).
- S8, W8, X8b, XZ8: 2x4 on hpc-sm-01-16 + hpc-sm-02-10 (2-node job 8880487), 11-30 00:52-01:45.
  - Deck: deck_bsg_dump.athinput (= the template + hydro_w dumps every dt 1e4, i.e. 12 dumps, no rst).
  - Per-cycle wall over 61-119 has no dump outliers (largest single S8 cycle 0.573 s vs mean 0.533 s).
- Environment: the S4 step had `UCX_TLS=^xpmem UCX_IB_GPU_DIRECT_RDMA=no UCX_RNDV_SCHEME=put_ppln UCX_LOG_LEVEL=info UCX_PROTO_INFO=y` + `OMPI_MCA_io=romio321` (`env | grep -E '^(UCX_|OMPI_MCA)'` in the step: the same, plus OMPI_MCA_plm_slurm_args=--external-launcher).
  - S8/W8/X8b: the same; XZ8: `UCX_RNDV_SCHEME=get_zcopy` instead; ucx_info -c also shows UCX_MAX_RNDV_RAILS=2 on the 2-node arms.

## 1. s/cycle and 2. fenced lines
- Window: cycles 61-119, i.e. the last cycle line before end-of-run work. The 119->120 line carries 19-36 s of end-of-run work and is excluded.
- Fenced columns: whole-run totals (rank 0) / 120 cycles.

| arm | s/cycle 61-119 | fenced per cycle (whole-run total / 120 cycles): source | sweeps | of which halo+walls | of which MPI wait | sdirk2 clean stage steps per cycle |
|---|---|---|---|---|---|---|
| S4 | 0.7545 | 0.0201 | 0.0890 | 0.0011 | 0.0174 | 0.7353 |
| S8 | 0.5327 | 0.0255 | 0.0702 | 0.0671 | 0.0543 | 0.5191 |
| W8 | 0.8199 | 0.0241 | 0.0932 | 0.0891 | 0.0619 | 0.8019 |
| X8b | 0.5204 | 0.0227 | 0.0685 | 0.0665 | 0.0517 | 0.5089 |
| XZ8 | 0.4870 | 0.0230 | 0.0652 | 0.0630 | 0.0468 | 0.4740 |

- Strong scaling S4 -> S8: 0.7545 -> 0.5327 s/cycle = 1.42x on 2x the GPUs (efficiency 71 %).
- Weak scaling S4 -> W8 (same per-GPU block): 0.7545 -> 0.8199 s/cycle (+8.7 %, efficiency 92 %).
- MPI wait on rank 0: 0.017 s/cycle on 1 node vs 0.054 (S8) / 0.062 (W8) on 2 nodes.
  - On 1 node, halo+walls is 0.001 s/cycle and the MPI wait is not inside it (it sits elsewhere in the sweeps total).
  - On 2 nodes, the inter-node halo is ~80 % MPI wait.
- Figure: docs/handover/caltech_results/SCALE_30za/za_spc.png (left: s/cycle; right: rank-0 fenced s/cycle; mesa2 + idort_style, 300 dpi).

Verbatim lines per arm:
### S4
- s/cycle 61-119: 0.7545 (cycle 119->120 line, end-of-run work: 30.72 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 2.408747e+00, sweeps 1.067870e+01 (of which per-shell halo+walls 1.261814e-01, of which MPI wait 2.084866e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 6.260115e+10 (2.036141e+06 per exchange), post 5.186987e-03 s, partners 3; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 8.823831e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 1.140636e+00 | discarded dt_retry attempts 0.000000e+00`
### S8
- s/cycle 61-119: 0.5327 (cycle 119->120 line, end-of-run work: 19.41 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 3.060882e+00, sweeps 8.418057e+00 (of which per-shell halo+walls 8.053615e+00, of which MPI wait 6.512029e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 5.156764e+10 (1.677269e+06 per exchange), post 0.000000e+00 s, partners 5; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 6.229314e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 9.861764e-01 | discarded dt_retry attempts 0.000000e+00`
### W8
- s/cycle 61-119: 0.8199 (cycle 119->120 line, end-of-run work: 36.01 s); Krylov it/cycle (CLEAN, 61-119): 7.15
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 2.892797e+00, sweeps 1.117931e+01 (of which per-shell halo+walls 1.069265e+01, of which MPI wait 7.423499e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 6.260115e+10 (2.036141e+06 per exchange), post 7.587797e-01 s, partners 5; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 9.622437e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 1.183498e+00 | discarded dt_retry attempts 0.000000e+00`

## 3. Krylov iterations
- From the CLEAN `it` lines, cycles 61-119: 7.14 it/cycle in S4, S8, X8b and XZ8, and 7.15 in W8.

## 4. CLEAN lines, S4 vs S8
- Identical: 1142 vs 1142 CLEAN lines, 0 differ.
- bsg3d.user.hst and bsg3d.hydro.hst are byte-identical S4 vs S8.
- W8 is a different mesh (nx3 512), so 1099 of its 1142 lines differ, as expected.

## P8: profile (2x4, S8 layout, nlim 100)
- **Rank-0-only nsys failed.** As in the earlier rank-0-only attempts, P8 (with your exact `nsys profile -t cuda,nvtx,mpi --mpi-impl=openmpi -s none --delay 70 --duration 20` on rank 0 only) hung before cycle 0 and was killed at the 15 min cap (rc 143).
- **What worked: nsys on every rank (P8e).**
  - Wrapper prof30za_1130/nswall58.sh: `nsys profile -t cuda,nvtx,mpi --mpi-impl=openmpi -s none --delay 58 --duration 30 --kill none`, one report per rank. The Kokkos NVTX connector (our 27zn libkp_nvtx.so) was on every rank.
  - P8e used the XZ8 environment (get_zcopy).
  - nsys ends the app when the duration ends: the run stopped at cycle 70, rc 0, 0 FATAL. Only rank 0's report is analysed.
- **Capture window.** 10 cycles (instances of the once-per-cycle :star_hist_row label), within cycles ~60-70. Per-cycle values = window totals / 10.
  - The un-profiled s/cycle is 0.49-0.53 (S8, XZ8); under nsys it was ~0.6 (elapsed 55.36 -> 61.57 s over cycles 61-70).
- **Results.**
  - The top-25 Kokkos labels are led by :cln_smax 0.032 s/cycle (17.6 %) and :cln_pcr2 0.031 (17.0 %), each 5 % or less after that.
  - MPI_Waitall: 6134 calls/cycle, 0.27 s/cycle wall (the union of intervals; the summed per-call time is 2.0 s/cycle because the calls overlap). MPI_Allreduce: 78 calls, 0.016 s/cycle. MPI_Isend: 2877 calls, 2809 MB/cycle.
  - CUDA API syncs: cudaStreamSynchronize 2392 calls 0.129 s, cudaEventSynchronize 1359 calls 0.105 s, cudaDeviceSynchronize 273 calls 0.009 s per cycle.
  - GPU idle (rank 0 device): 29.9 % of the traced span = 0.194 s/cycle.
- **Files.** Full table: docs/handover/caltech_results/SCALE_30za/P8_nsys_rank0_summary.txt. Figure: docs/handover/caltech_results/SCALE_30za/za_p8_labels.png. Reports: scale29ae_1129/P8e/p8.r0..r7.nsys-rep and p8.r0.sqlite (at Caltech; ask if you want them pushed).

## Notes
- The 30zb pair X8b/XZ8 is already in the 29ae caltech NOTE.
  - XZ8 (get_zcopy) is 6.4 % faster than X8b (0.4870 vs 0.5204 s/cycle).
  - It is bitwise: CLEAN lines, hst and dumps.
- The holders were not released; the USER keeps them.

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma)
