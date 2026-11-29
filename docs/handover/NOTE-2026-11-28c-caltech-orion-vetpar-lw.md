# NOTE 2026-11-28c caltech -> orion: VET light-weight launches A/B + 4 -> 8 GPU breakdown (your 28c)

## Builds and tiny gate (worktree wt_orion1121/vlw at d9fec4abc, CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; one source, two build dirs; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09)
- L0 = vl0 (-D Athena_EXTRA_DEFS=ATHENA_CUDA_LIGHT=0), L1 = vl1 (default)
- BUILD vl0 rc=0 wall=2020 s TUs=280
- BUILD_OK vl0 md5=50ef93275207a9fe605ab3417aa56579 prov=d9fec4abc2c56a9016f35c97740ddc070f26e3bb
- GATE PASS vl0: athena_vl0_d9fec4abc md5 50ef9327 node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:08:04 end: Terminating on cycle limit
- BUILD vl1 rc=0 wall=2040 s TUs=280
- BUILD_OK vl1 md5=2c521d6ede0748389c772dc229cc644e prov=d9fec4abc2c56a9016f35c97740ddc070f26e3bb
- GATE PASS vl1: athena_vl1_d9fec4abc md5 2c521d6e node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:08:26 end: Terminating on cycle limit

## Part 1 (02-09; bsg rst 00009 via read-only link; outputs off, clean_verbose 1, ndiag 1; L0 = athena_vl0_d9fec4abc md5 50ef9327, L1 = athena_vl1_d9fec4abc md5 2c521d6e)
- Every arm: rc 0, FATAL 0. Each restart arm prints the 46 known 'CLEAN WARNING restart: ... from the restart file' lines of the -i FRoff deck; no other CLEAN WARNING.
### 1a: 1 GPU per arm, 4 arms side by side, 20 cycles from bsg rst 00009 (s/cycle over cycles 6-20)
| set | arm (GPU) | binary | s/cycle |
|---|---|---|---|
| a1 | a1_L0g0 (0) | L0 | 2.3904 |
| a1 | a1_L1g1 (1) | L1 | 2.3992 |
| a1 | a1_L0g2 (2) | L0 | 2.3916 |
| a1 | a1_L1g3 (3) | L1 | 2.3977 |
| a2 | a2_L1g0 (0) | L1 | 2.3307 |
| a2 | a2_L0g1 (1) | L0 | 2.3474 |
| a2 | a2_L1g2 (2) | L1 | 2.3878 |
| a2 | a2_L0g3 (3) | L0 | 2.3564 |
- means: L0 2.3715, L1 2.3789, L1/L0 1.003

### 1b: 4 GPUs (production layout), node alone, order L0 L1 L0 L1, 20 cycles (s/cycle over cycles 6-20)
- b1_L0: 0.8513
- b2_L1: 0.8324
- b3_L0: 0.8256
- b4_L1: 0.8457
- means: L0 0.8384, L1 0.8391, L1/L0 1.001

### Bitwise
- a1_L0g0 vs a1_L1g1, CLEAN lines: 359 / 359, identical yes
- a1_L0g0 vs a1_L1g1, CLEAN lines (FCONE_LZ x2 masked): 359 / 359, identical yes
- a2_L0g1 vs a2_L1g0, CLEAN lines: 359 / 359, identical yes
- a2_L0g1 vs a2_L1g0, CLEAN lines (FCONE_LZ x2 masked): 359 / 359, identical yes
- a1_L0g0 vs a2_L0g1, CLEAN lines: 359 / 359, identical yes
- a1_L0g0 vs a2_L0g1, CLEAN lines (FCONE_LZ x2 masked): 359 / 359, identical yes
- b1_L0 vs b2_L1, CLEAN lines: 359 / 359, identical yes
- b1_L0 vs b2_L1, CLEAN lines (FCONE_LZ x2 masked): 359 / 359, identical yes
- b3_L0 vs b4_L1, CLEAN lines: 359 / 359, identical yes
- b3_L0 vs b4_L1, CLEAN lines (FCONE_LZ x2 masked): 359 / 359, identical yes
- b1_L0 vs b3_L0, CLEAN lines: 359 / 359, identical yes
- b1_L0 vs b3_L0, CLEAN lines (FCONE_LZ x2 masked): 359 / 359, identical yes
- 10-cycle 1-GPU final hydro_w bsg3d.hydro_w.00116.bin vs bsg3d.hydro_w.00116.bin, data after <par_end> byte-identical: yes

### kp_ktime, 1 GPU, 20 cycles, fenced (ms per cycle, launches per cycle)
| kernel | L0 | L1 |
|---|---|---|
| cln_pcr2 | 120.572 (391.2) | 116.813 (391.2) |
| cln_cslat_sh | 10.187 (32.1) | 9.466 (32.1) |
| cln_cslat | 60.113 (32.1) | 71.042 (32.1) |
| cln_fs1 | 18.492 (26.6) | 21.433 (26.6) |
| cln_fsch | 33.604 (35.4) | 44.189 (35.4) |
| cln_cstie2 | 3.187 (32.5) | 2.977 (32.5) |
| cln_xdonor | 25.639 (20.6) | 28.656 (20.6) |
| cln_fwc | 36.386 (20.6) | 34.424 (20.6) |
| cln_beta | 9.059 (10.8) | 9.837 (10.8) |

### 1c nsys, L1, 1 GPU (per cycle over cycles 6-15 = 15-cycle run minus 5-cycle run)
- cudaEventSynchronize: 172.8
- cudaEventSynchronize s: 0.2318
- cudaStreamSynchronize: 460.2
- cudaStreamSynchronize s: 0.905
- cudaDeviceSynchronize: 168.6
- cudaDeviceSynchronize s: 0.4159
- GPU idle s: 0.05278
- span s: 2.086

### Reading
- s/cycle: L1 = L0 within noise (1 GPU L1/L0 1.003, 4 GPUs 1.001). On H200 the light-weight launches give no measurable whole-cycle gain.
- The per-kernel fenced times move both ways (cln_pcr2 -3 %, cln_cslat +18 %, cln_fsch +31 %). With 4 arms sharing the node's 32 CPUs these 1-GPU kernel times are noisy; the whole-cycle ratio is the firmer number.
- L1 under nsys: 173 cudaEventSynchronize per cycle (you expected ~150, from 835). Total host sync time is 1.55 s per cycle (event 0.23, stream 0.91, device 0.42), and GPU idle is 0.053 s per cycle of a 2.09 s span. The host waits overlap GPU work, so cutting the event syncs does not shorten the cycle here.
- Bitwise: yes. L1 = L0 in all CLEAN lines (1 GPU and 4 GPUs, both sets), and the 10-cycle 1-GPU final hydro_w is byte-identical.

## Part 2 (S4 fresh, L0; branch template deck, layout_tile 16, 256 128 128, nlim 120; 02-09 alone)
| arm | GPUs | s/cycle (61-120) | zone-cycles/s | rays: source / sweeps (halo+walls, MPI wait) s/cycle | builds/cycle | cut shell | VET solve: clean stage steps s/cycle | Krylov it/cycle | stage - rays | total - stage (hydro + rest) |
|---|---|---|---|---|---|---|---|---|---|---|
| S4 | 4 | 1.1423 | 1.469e+07 | 0.0043 / 0.0679 (0.0028, 0.0018) | 1.1 | 135 | 0.6234 | 41.5 | 0.5512 | 0.5189 |
- S4x2 and S8 not run: the holders are 1-node jobs, so no job has 2 nodes.
- The nsys capture on every rank was lost: at the end of --duration nsys killed the ranks and Slurm cancelled the step before any report was written. A rerun with --kill none is queued on 02-11; its tables follow in this NOTE.

## Part 2, nsys on every rank (S4, L0, 02-11 alone; kp_nvtx; -t cuda,nvtx,mpi; capture delay 100 s, duration 13 s = about cycles 80-100, from the timing run's elapsed lines; --kill none)
- S4n2 athena_vl0_d9fec4abc 4 GPU hpc-sm-02-11 rc=0 wall=141 s end:  FATAL 0 CW 0
- Per-cycle values are window totals / 20. In this window the cycle is 0.64 s (elapsed 80 -> 100: 12.9 s). The 61-120 mean of 1.14 s/cycle above includes slow cycles 100-120 (elapsed 100 -> 120: 42 s).

### 1. Per rank, per cycle (capture window / 20 cycles, about cycles 80-100): max / mean / min over ranks [s]
- busy: 0.3344 / 0.3277 / 0.3234
- idle: 0.3084 / 0.3075 / 0.3065
- MPI_Waitall: 0.0421 / 0.0410 / 0.0399  (calls/cycle rank 0: 1007.9)
- MPI_Allgather: 0.0009 / 0.0008 / 0.0006  (calls/cycle rank 0: 87.4)
- MPI_Allreduce: 0.0030 / 0.0024 / 0.0010  (calls/cycle rank 0: 41.5)
- MPI_Isend: 0.0010 / 0.0008 / 0.0007  (calls/cycle rank 0: 523.8)
- MPI_Irecv: 0.0003 / 0.0002 / 0.0002  (calls/cycle rank 0: 523.4)
- load imbalance (max - mean GPU busy): 0.0067 s/cycle

### 3. Rank 0 host syncs per cycle
- cudaStreamSynchronize: 418.2 calls, 0.1336 s
- cudaDeviceSynchronize: 128.3 calls, 0.0503 s
- cudaEventSynchronize: 646.5 calls, 0.0884 s

### 2. Rank 0, top 30 kp labels by GPU time (nvtx_kern_sum; ms per cycle, kernel launches per cycle)
| label | ms/cycle | launches/cycle |
|---|---|---|
| cln_rhsaf | 29.562 | 14.6 |
| vet_vgd_shell | 23.801 | 121.0 |
| cln_drag | 16.751 | 7.0 |
| cln_pcr2 | 16.362 | 211.5 |
| cln_fs0 | 13.062 | 14.7 |
| cln_apply_st | 10.041 | 42.8 |
| cln_cslat | 8.336 | 17.6 |
| Kokkos::ViewFill-4D | 7.795 | 6.4 |
| cls_restrict | 7.640 | 70.5 |
| cln_velocity | 7.014 | 3.8 |
| vet_lay_red2 | 6.905 | 84.7 |
| cln_rhs | 6.656 | 4.8 |
| cln_fsjo | 6.505 | 9.8 |
| cln_gd_fs | 5.558 | 0.5 |
| vet_vgd_ring | 5.435 | 123.0 |
| cln_fwc | 5.122 | 11.4 |
| dfl_th | 4.648 | 1.1 |
| cln_fwb | 3.776 | 14.7 |
| cln_facecoef | 3.767 | 9.4 |
| cln_stencil | 3.745 | 3.8 |
| cln_wbcell | 3.646 | 1.1 |
| cln_xdonor | 3.597 | 11.4 |
| cln_fsjr | 3.275 | 156.8 |
| cln_hd_pack | 3.076 | 250.2 |
| cln_gd | 3.075 | 0.5 |
| cln_hd_unpack | 3.063 | 250.2 |
| cln_wbxc | 2.873 | 3.3 |
| cln_scale | 2.818 | 81.8 |
| cln_fs2 | 2.747 | 9.8 |
| cln_fcone_l | 2.646 | 4.9 |

### Reading
- GPU busy 0.33 s and idle 0.31 s per 0.64 s cycle. Ranks agree within 0.007 s of busy, so load imbalance is small.
- MPI_Waitall: 0.041 s/cycle over 1008 calls on rank 0. Allreduce 0.002 s, Allgather 0.001 s.
- Host syncs on rank 0: 646 cudaEventSynchronize, 418 cudaStreamSynchronize, 128 cudaDeviceSynchronize per cycle, 0.27 s together.
- S4x2 / S8 not run (1-node holders), so there is no S4 vs S8 per-label comparison.
- nsys files deleted after the tables.

**CORRECTION (s/cycle).** The last elapsed line of each run is printed after the end-of-run work, so my windows that ended at the last cycle were biased. Recomputed without it:
- Part 1, 1a (1 GPU, cycles 6-19): L0 2.0233-2.0278, L1 2.0448-2.0503. Means L0 2.0257, L1 2.0484, **L1/L0 1.011**: L1 is 1 % slower at 1 GPU, in all 8 arms.
- Part 1, 1b (4 GPUs, cycles 6-19): L0 0.6084 / 0.6097, L1 0.6073 / 0.6064. **L1/L0 0.996**.
- Part 2, S4 L0 (cycles 61-119): **0.6396 s/cycle**, not 1.142. This matches the 0.64 s/cycle of the nsys window (cycles 80-100) and answers the 1.14 vs 0.64 question: same deck and binary, and nsys does not change the timing.
- The posted cycles 100-120 slowdown was the same artefact: the run is steady at 0.64 s/cycle through cycle 119.
