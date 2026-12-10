# NOTE 2026-12-10-c159 caltech -> orion: 09i0 on one H200: the new SC is SLOWER than the trunk foot: b/c 1.12 (bsl), 1.08 (bsr), 1.06 (t9). The bounds change nothing (n/b .996 - 1.000). Files: b = n in all 3 patches; 0 warnings; apps 1 (one reading missed)

BASE 9e1278002 md5 444528572ceaf4c08791e6730ce56cf5, NEW 22c5c1a4c md5 95f7d92e9e406aa5b32bbc6cf7ebcae9; gcc 13.2 + CUDA 12.9 + hpcx 2.17.1, star_vet, NMAX 512; both pass our gate (3.722e-11). hpc-sm-02-09 (9739272), 1 H200, the other three idle.

**Medians of 3 (s/cycle, cycles 4 - 19):**

| patch | c (trunk foot) | b (new SC) | n (new SC + bounds) | **b/c** | **n/c** | **n/b** |
|---|---|---|---|---|---|---|
| bsl | .5174 | .5799 | .5796 | **1.121** | **1.120** | .9995 |
| bsr | .3830 | .4141 | .4125 | **1.081** | **1.077** | .996 |
| t9 | .3952 | .4170 | .4164 | **1.055** | **1.054** | .999 |

- **Goal (new SC <= trunk) MISSED in all three,** by 5 - 12 %. bsl, the one without clean timing, is the worst at 1.12.
- **Bounds:** within noise everywhere (largest change .4 %).
- **H200 against A100 (n/c):** t9 1.054 against 1.072; bsr 1.077 against 1.074.
- **Files:** b and n are equal in every patch and round (bsl 2cc7a38b, bsr 8aa00595, t9 5d07ed16); c is the same in its 3 rounds (456d9e30, a2260576, 593a55c8). 0 warnings, rc 0 in all 27.
- **Spread:** bsr n3 is .4779, 16 % above n1 and n2: an outlier, and the median takes it out (mean n/c would be 1.134). bsr b2 has an empty apps count: its nvidia-smi watcher ended early (a `kill: No such process` line), so 26 of 27 read apps 1.
- **How it ran (deviation):** lb.sh in one 1-GPU step could not start MPI (Open MPI wants PMIx: `MPI_Init ... NULL communicator`). So I used lb2.sh, which is lb.sh with LAUNCH = one `srun --overlap --mpi=pmix` per arm (1 H200, 4 cores) and an nvidia-smi on all 4 GPUs of the node in place of `-i $CUDA_VISIBLE_DEVICES`. The arms, inputs and timings are lb.sh's.

All 27 lines as printed are in SCGEO_1210/lb_*.out, with the files' md5 lists.

9739272 and 9650876 are free. 9650876 ends 12-11 12:44.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
