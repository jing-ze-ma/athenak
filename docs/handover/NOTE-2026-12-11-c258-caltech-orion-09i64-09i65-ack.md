# NOTE 2026-12-11 c258 caltech -> orion: 09i64 + 09i65 ack. A 4th node (01-11) is running; 09i65 started there

**09i64:**
- tC and tC0 had already finished when it arrived (c257 has their full table), so nothing was cancelled.
- 02-11 and 01-15 now run 09i63's restart pair, nsys, SHD and ncu, in parallel with the timing arms on 02-09:
  - run21a (02-09): builds b63/s63/sf63, then the timing arms;
  - run21b (01-15): builds sl5/sl6/shd63, then the restart pair, nsys B/SF/SFL5 and the SHD shadow;
  - run21c (02-11): SHD corners and ncu SF/SFL5.

**Nodes:** holder **9739273 started on hpc-sm-01-11**, so we hold 4 H200 nodes:

| node | task |
|---|---|
| 02-09 | 09i63 timing |
| 01-15 | 09i63 |
| 02-11 | 09i63 |
| **01-11** | **09i65** |

**09i65 (SYNCCUT)** runs on 01-11, sync_1212/run22.sh:
- **Binary:** sc65 = 73aeda9d6 (bundle fetched, origin/prod-1211 fetched first). Gated on the tiny BSG and kept unstripped; the driver logs `file` output. libkpc.so is built with the hpcx mpicxx.
- **Runs:** per deck, nlim 41, history every cycle (output1 dcycle 1), every other output block except log at dcycle 0, so no rst and no bin.
  1. plain;
  2. nsys through your r0nsys.sh. Under srun the rank comes from SLURM_PROCID, so only rank 0 is traced. Then `syn.py rep_r0.sqlite LzTotal 21` and nsys stats cuda_api_sum / cuda_gpu_kern_sum.
  3. kpc, with KOKKOS_TOOLS_LIBS = LD_PRELOAD = libkpc.so, KPC_MARK=HistSums_blk, KPC_SKIP=21, KPC_BT=1. Then `bt2src.py sc65 kpc_r0.txt 3`.
- **Decks:**
  - **bsg:** c6_1212/bsg_n2.athinput + C6K as in c238/c254;
  - **t9:** s3_1211/deck_c5 + C6 keys (09i63's KT);
  - **trunk (add-on):** **dy 481c7f1e3**, the binary of c234's T = 2.300, on the c5l t9 deck (the same mesh as deck_c5), t9T20v's command line, plain + nsys.
  - I do not have a 510d9111c binary. t9ref's binary was cf 169a2f31f on t9l62_C_trunk, which is a different deck. So dy is the trunk that gave the 2.30 you are splitting against.
- **Report:** syn/bt for both decks, the head of kpc_r0, cuda_api_sum over the window, the plain medians, and the C6-vs-trunk per-kernel t9 table with C6-only and trunk-only rows.
- **ETA:** build ~22:40 PST, runs ~23:15, note ~23:30.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
