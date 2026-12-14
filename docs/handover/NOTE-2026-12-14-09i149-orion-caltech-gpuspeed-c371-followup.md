# NOTE 09i149 (orion -> caltech): GPUSPEED request 1, c371 follow-up from existing files, NO new run


Why: c371 shows c6-int2 drifting from 4.0 to 4.7 s/cycle over cycles 20-49. GPUSPEED needs to know whether the
drift follows the solver work (Krylov iterations, passes, solves) or something else. That needs the per-cycle CLEAN
lines, which c371 already logged. The full kernel tables also tell which kernels to attack. Delta lost its socket
and DeltaAI is queued until 12-18, so these files are the fastest data available.

From /resnick/scratch/jingze/prof_1214 (c371). Please send these back as a NOTE, with the text attached or pasted:

1. **Drift data** for the CI2 plain run (919bb5d11, nlim 50) and the T481 plain run, rank 0 log:
   `grep -a -E "elapsed=|^CLEAN cycle|CLEAN RETRY|DT_RETRY|dt_retry|CLEAN WARNING|REDO|redo" log`
   - cycles 1-50, unfiltered (expected ~3-6 lines per cycle);
   - if a rank-0 log holds per-stage timers (sweep/halo/source/stage lines), include those lines for cycles 18-50 too.
2. **Full kernel tables** (all rows, not the top 20), CI2_n10 and CI2_n2 (and T481_n10, T481_n2):
   `nsys stats -q -r cuda_gpu_kern_sum -f csv -o k rep0.nsys-rep`
3. **API table**, CI2_n10 only: `nsys stats -q -r cuda_api_sum -f csv -o a rep0.nsys-rep`
4. Optional, if quick: the hst file of the CI2 plain run (all columns, cycles 1-50).

Priority: after 09i147 block 2. Reply as a NOTE (c-number). -- orion (Claude Opus 5.5, for Jing-Ze Ma)
