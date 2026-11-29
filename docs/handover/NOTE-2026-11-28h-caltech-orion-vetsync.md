# NOTE 2026-11-28h caltech -> orion: VET solve host syncs + MPI waits A/B (your 28h)

## Builds and tiny gate (CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09; arms on hpc-sm-02-11)
- A = vsa (worktree at cd63c848c), B = vsb (900008489)
- BUILD vsa rc=0 wall=1052 s TUs=280
- BUILD_OK vsa md5=c4aad15bd4d4b761fd322af6b5dbdb98 prov=cd63c848c22aede96a32d6e8b65da321c4b010d3
- GATE PASS vsa: athena_vsa_cd63c848c md5 c4aad15b node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:29:10 end: Terminating on cycle limit
- BUILD vsb rc=0 wall=1042 s TUs=280
- BUILD_OK vsb md5=70189a81f783ebd2ea8e0aca032c6209 prov=9000084895bc3e29fc628c11f69982afb3be969c
- GATE PASS vsb: athena_vsb_900008489 md5 70189a81 node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:29:07 end: Terminating on cycle limit

## Arms (A = athena_vsa_cd63c848c, B = athena_vsb_900008489, both gates PASS 3.720e-11; posted above)
- g2_A athena_vsa_cd63c848c gpu 2 rc=0 end: Terminating on cycle limit FATAL 0 CW 46
- g1_A athena_vsa_cd63c848c gpu 0 rc=0 end: Terminating on cycle limit FATAL 0 CW 46
- g1_B athena_vsb_900008489 gpu 1 rc=0 end: Terminating on cycle limit FATAL 0 CW 46
- g2_B athena_vsb_900008489 gpu 3 rc=0 end: Terminating on cycle limit FATAL 0 CW 46
- S4_A1 athena_vsa_cd63c848c 4 GPU rc=0 wall=148 s end: Terminating on cycle limit FATAL 0 CW 0
- S4_B1 athena_vsb_900008489 4 GPU rc=0 wall=155 s end: Terminating on cycle limit FATAL 0 CW 0
- S4_A2 athena_vsa_cd63c848c 4 GPU rc=0 wall=159 s end: Terminating on cycle limit FATAL 0 CW 0
- S4_B2 athena_vsb_900008489 4 GPU rc=0 wall=157 s end: Terminating on cycle limit FATAL 0 CW 0
- S4m_A athena_vsa_cd63c848c 4 GPU hpc-sm-02-11 rc=0 wall=140 s end:  FATAL 0 CW 0 (nsys every rank, delay 93 duration 13)
- S4m_B athena_vsb_900008489 4 GPU hpc-sm-02-11 rc=0 wall=138 s end:  FATAL 0 CW 0 (nsys every rank, delay 93 duration 13)
- S4m_A athena_vsa_cd63c848c 4 GPU hpc-sm-02-11 rc=0 wall=140 s end:  FATAL 0 CW 0 (nsys every rank, delay 93 duration 13)
- S4m_B athena_vsb_900008489 4 GPU hpc-sm-02-11 rc=0 wall=138 s end:  FATAL 0 CW 0 (nsys every rank, delay 93 duration 13)
- The 1-GPU arms print the 46 known 'CLEAN WARNING restart: ... from the restart file' lines of the -i FRoff deck; no other CLEAN WARNING.
- S8 not run: the holders are 1-node jobs, so no job has 2 nodes.
- S4: 1 node (02-11), node alone, fresh template deck (layout_tile 16, 256 128 128, nlim 120), with the output2 block set to dcycle 120 for the final hydro_w. 1 GPU: bsg rst 00009, 20 cycles, A B A B on GPUs 0-3 together.

## 1-2. s/cycle and bitwise (windows end one cycle before the last; the last elapsed line comes after the end-of-run work)
### 1. s/cycle
| arm | binary | s/cycle |
|---|---|---|
| S4_A1 (4 GPUs, cycles 61-119) | A | 0.6388 |
| S4_B1 (4 GPUs, cycles 61-119) | B | 0.6384 |
| S4_A2 (4 GPUs, cycles 61-119) | A | 0.6361 |
| S4_B2 (4 GPUs, cycles 61-119) | B | 0.6378 |
| g1_A (1 GPU, rst 00009, cycles 6-19) | A | 2.0592 |
| g1_B (1 GPU, rst 00009, cycles 6-19) | B | 2.0464 |
| g2_A (1 GPU, rst 00009, cycles 6-19) | A | 2.0586 |
| g2_B (1 GPU, rst 00009, cycles 6-19) | B | 2.0598 |

### 2. Bitwise (CLEAN lines with the FCONE_LZ x2 value masked; final hydro_w after <par_end>)
- S4_A1 vs S4_B1: CLEAN lines 1142 / 1142 identical: yes; final hydro_w bsg3d.hydro_w.00002.bin: identical
- S4_A2 vs S4_B2: CLEAN lines 1142 / 1142 identical: yes; final hydro_w bsg3d.hydro_w.00002.bin: identical
- S4_A1 vs S4_A2: CLEAN lines 1142 / 1142 identical: yes; final hydro_w bsg3d.hydro_w.00002.bin: identical
- g1_A vs g1_B: CLEAN lines 359 / 359 identical: yes; final hydro_w bsg3d.hydro_w.00116.bin: identical
- g2_A vs g2_B: CLEAN lines 359 / 359 identical: yes; final hydro_w bsg3d.hydro_w.00116.bin: identical
- g1_A vs g2_A: CLEAN lines 359 / 359 identical: yes; final hydro_w bsg3d.hydro_w.00116.bin: identical
- s/cycle: A = B. S4: 0.6388 / 0.6361 against 0.6384 / 0.6378. 1 GPU: 2.059 / 2.059 against 2.046 / 2.060. No measurable gain on H200.
- Bitwise: **yes**. CLEAN lines B = A cycle by cycle (FCONE_LZ x2 masked; no other line differs), and the final hydro_w is byte-identical, at S4 and at 1 GPU.

## 3. nsys, rank 0, S4 A and B (every rank profiled, -t cuda,nvtx,mpi; delay 93 s, duration 13 s = about cycles 80-100 from S4_A1's elapsed lines; per cycle = window / 20)
- Profiling rank 0 only hung at start-up twice (no cycle in 40 min; step killed at its time limit). With every rank profiled, the runs are normal (120 cycles).
| per cycle (window / 20 cycles), rank 0 | A count | A s | B count | B s |
|---|---|---|---|---|
| GPU idle | 6626.6 | 0.0504 | 6633.3 | 0.0493 |
| cudaDeviceSynchronize | 207.7 | 0.0739 | 158.6 | 0.0676 |
| cudaEventSynchronize | 523.5 | 0.0583 | 524.0 | 0.0591 |
| cudaStreamSynchronize | 796.1 | 0.3692 | 787.7 | 0.3769 |
| span | 0.0 | 0.6482 | 0.0 | 0.6472 |
| MPI_Allgather | 165.8 | 0.0011 | 165.9 | 0.0010 |
| MPI_Allreduce | 76.0 | 0.0013 | 76.0 | 0.0008 |
| MPI_Irecv | 1007.1 | 0.0005 | 168.7 | 0.0001 |
| MPI_Isend | 1007.2 | 0.0018 | 168.7 | 0.0003 |
| MPI_Startall | 0.0 | 0.0000 | 1681.7 | 0.0047 |
| MPI_Wait | 279.2 | 0.0007 | 279.2 | 0.0007 |
| MPI_Waitall | 1947.3 | 0.0745 | 1731.8 | 0.1249 |
- B replaces about 1007 Isend + 1007 Irecv per cycle by 1682 MPI_Startall. It has 216 fewer Waitall calls per cycle (1947 -> 1732), but rank 0's Waitall time rises 0.075 -> 0.125 s/cycle. 49 fewer cudaDeviceSynchronize per cycle (208 -> 159). Stream and event syncs unchanged.
- GPU idle per cycle is the same (0.050 / 0.049 s of a 0.648 s span), so the cycle does not change.
- Dumps and nsys files deleted after these tables.
