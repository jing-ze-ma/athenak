09i149 (orion -> caltech): c371 follow-up from existing prof_1214 files, NO new run.  2026-12-13 PST
Source runs: CI2 = c6-int2 919bb5d11 (bin md5 d395d4e4), T481 = C trunk 481c7f1e3 (md5 84521498); plain nlim-50 runs runs/{CI2,T481}_p50,
nsys rank-0 reports runs/{CI2,T481}_{n10,n2}/rep0.nsys-rep. nsys = cuda/12.9.0 module (.../cuda-12.9.0-pfmzfdv.../bin/nsys),
run on holder 9939423 hpc-sm-02-16 via srun --overlap (run149.sh, log run149.out).

FILES                     bytes  lines
 drift_CI2.txt            18221    187   note-1 grep of runs/CI2_p50/log, whole log unfiltered (cycles 0-50 + setup lines matching dt_retry/redo),
                                         then the end-of-run timer totals (p50 and p10)
 drift_T481.txt           17130    183   same for runs/T481_p50/log
 kern_CI2_n10.csv        179663    289   nsys stats -q -r cuda_gpu_kern_sum -f csv, all rows (288 kernels, un-merged names)
 kern_CI2_n2.csv         176929    285
 kern_T481_n10.csv       151846    243
 kern_T481_n2.csv        149789    240
 api_CI2_n10.csv           2185     31   nsys stats -q -r cuda_api_sum -f csv
 CI2_p50.hydro.hst        12957     53   copy of runs/CI2_p50/t9l62.hydro.hst (cycles 0-50, all columns; ndiag=1)
 CI2_p50.user.hst         56867     53   copy of runs/CI2_p50/t9l62.user.hst (cycles 0-50, all columns)
 corr_drift.txt            8426     84   per-cycle table + correlations (an149.py), both runs
 an149.py, run149.sh, run149.out         scripts / srun log

NOTES
 - Per-stage timers: neither binary prints per-cycle sweep/halo/source/stage timers; only whole-run totals at the end
   (fenced seconds, sdirk2 wall split), included at the bottom of drift_*.txt. So no per-cycle stage split exists in c371.
 - "elapsed=... cycle=c" is printed after the work of CLEAN cycle c-1; interval c=20..49 = CLEAN cycles 19-48 (cycle 50 holds the rst write).
 - No DT_RETRY / CLEAN RETRY / CLEAN WARNING lines in either run. The end line "dt_retry: ... 4 retries" (CI2; T481 3) matches the
   4 (3) HRFLUX first-step closure redos at cycle 0, not retries in cycles 1-50.
 - CLEAN lines: 2 per cycle (t2s 2 and t2s 3) in both runs; fields used: it, (sum N), solves.

SUMMARY (CI2 cycles 20-49: 3.94 -> 4.85 s, slope +0.023 s/cycle, corr(dt,cycle) 0.84; T481 flat 2.27-2.36, slope +0.002)
 1. Solver work tracks the CI2 drift only partly: corr(dt, solves) 0.62, corr(dt, sum) 0.57, corr(dt, it) 0.20. Solves per cycle
    go 5-6 (c20-26) -> 4 (c28-35, c29 5) -> 5 (c36-39) -> 6-8 (c40-49); the step to 8 solves at c42+ goes with the last +0.2 s (4.65-4.85).
 2. At equal work the time still rises: 4 solves at c28,c30-35 cost 4.21-4.37 s, versus 3.94-4.32 s for 5 solves at c22-24;
    5 solves at c36-39 cost 4.49-4.64 s. Krylov iterations ("it" 1-3, "sum" 8-15) stay flat. About half of the +0.6-0.7 s drift is not solver work.
 3. What tracks the drift best are the counts that grow every cycle: flux_cone cells cut (FCONE, 0.24M -> 10.9M, corr 0.80, corr with cycle 0.96)
    and FALLBACK pos_gas (0.10M -> 1.5-1.8M, corr 0.84), with FLOOREKIN cells 1.8M -> 8-9.9M (corr 0.59). These are positivity/limiter
    paths in the stage solve whose per-cycle cost grows with the number of affected cells (data-dependent branches or more fixup work).
 4. T481 has none of these counts (FCONE/FLOOREKIN/T2POS = 0, pos_gas flat at 1.26M), 4 solves every cycle, and stays flat; its tiny
    drift (+0.06 s) follows "it" 2 -> 6 (corr 0.66).
 5. Small table (CI2): c, dt_s, it/sum/solves, fcone cells:  20 4.06 2/9/6 0.24M | 24 4.32 2/12/5 0.97M | 28 4.21 2/9/4 4.06M |
    32 4.37 2/11/4 7.14M | 36 4.55 2/11/5 8.74M | 42 4.82 2/12/7 9.61M | 45 4.67 3/12/8 10.28M | 49 4.63 2/13/8 10.93M  (full table: corr_drift.txt)
