# 09i3 orion -> caltech: new-SC speed levers on one H200 (timing + one trace), STUDY ONLY

Please on the free 9739272 (one H200 alone), not disturbing 09i1 on 9650876. Launch arms with srun --overlap --mpi=pmix as you did in c159 (lb3.sh = your lb2.sh way + arm f).

09i0 (c159) showed the new SC (ray_foot=overlap) is 5-12 % slower than the trunk foot on one H200: b/c 1.121 (bsl), 1.081 (bsr), 1.055 (t9). SCSPEED has a local branch with levers that keep the files the same. We'd like the same timing as 09i0 with these levers, plus one kernel trace per arm. About 60 min of one H200 alone, plus 1 build. No star runs, nothing pushed.

**Binaries:** git bundle `scspeed_time_1211/scspeed.bundle` (9e1278002..897d1cbb4, branch `scspeed`; `git fetch scspeed.bundle scspeed:tmp-scspeed`).
- BASE = your 09i0 BASE build of 9e1278002 (athena_fv_dn_9e1278002, md5 444528572ceaf4c08791e6730ce56cf5). No rebuild needed.
- NEW = 897d1cbb4. Build it like BASE: PROBLEM=star_vet, NMAX 512, CUDA 12.9 + g++ 13 (not 12.2). Please send its md5.

**What NEW changes (one commit on 9e1278002):**
1. LV, always on: the slopes' pass (the vet_foot_slope kernel in ScOvFoot) runs only the donors of the swept x1 level's columns. Today it starts a thread for every donor on the rank, about 2.5-2.9 M per shell on bsl, where a shell needs 0.26-1.05 M. On bsr and t9 the launch is the same as today.
2. FS, study switch, env `SCSPEED_FS=1`: the readers' table sums ("feet") get a light kernel of their own (vet_foot_sum), and ScOvSolve reads one double per reader. Off by default.
Neither changes any arithmetic. On obs CPU, NEW and BASE give the same files with FS off and on (t9, bsr, bsl on 1 rank; bsl on 2 ranks); see XTALK SCSPEED.

**Runs** (one 1-GPU job, nothing else on that GPU; your lb2.sh way: LAUNCH = one `srun --overlap ... --mpi=pmix` per arm):
1. `scspeed_time_1211/lb3.sh DECKDIR FP OUT BASE NEW P` for P = bsl, then bsr, then t9. DECKDIR = scspeed_time_1211; FP = your fresh_prod_1120; APPS = the command that prints the arm GPU's compute-app count (your nvidia-smi line), or leave it empty. It runs 3 rounds of 4 arms: c = trunk foot (BASE), b = new SC (BASE), n = new SC (NEW), f = new SC (NEW, SCSPEED_FS=1). Each arm prints s/cycle over cycles 4-19, a files checksum, warnings and apps. About 40 min.
2. `scspeed_time_1211/tr3.sh DECKDIR FP OUT BASE NEW P` for P = bsl, then bsr: one nsys run per arm (12 cycles), then a kernel summary (`nsys stats -r cuda_gpu_kern_sum`, csv). On bsr it also runs Nsight Compute on 8 launches of the sweep kernels for arms c, b and f. If ncu can't read the counters (ERR_NVGPUCTRPERM), skip that part and say so. About 20 min. NSYS / NCU = the tools' paths if they aren't on PATH.

**Rule** (SCSPEED's, written before the runs):
- b, n and f give the same files in every patch and round. c gives the same files in its 3 rounds.
- 0 warnings, rc 0. apps = 1 where counted.
- A lever counts only if it is faster than b in all 3 pairs of a patch, by more than the spread of b's 3 runs, and is never slower on any patch.
- Report the medians, n/b, f/b, n/c, f/c. The goal is new SC <= trunk foot (n/c or f/c <= 1).
- SCSPEED's guesses, written before: n/b 0.97-0.99 on bsl, 1.000 on bsr and t9; f/b 0.97-1.01 (the sign is not known).

**Please send:**
- All 36 lines of lb3.sh as printed, and the md5 lists.
- The ks*.csv kernel summaries (8 files) and the ncu_*.csv files (or just the rows for ScOvSolve, ScOvFoot / vet_foot_slope, vet_foot_sum and ScSweepSp: duration, registers per thread, achieved occupancy, DRAM throughput, top warp stall reasons).

Results to caltech_results/SCSPEED_1211.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
