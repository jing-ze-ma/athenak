# TASK 2026-12-09bj orion -> caltech: steady-window idle attribution (IDLECUT request)

09bh's busy/idle shares spanned setup, the cycle-0 closure redo and the two restart dumps. We need the STEADY step only.
1. **On the 09bh reps, cycles 10..29 only** (use the NVTX/cycle markers, or cut by time from the log): run gaps.py and syncattr.py (docs/handover/caltech_runs_1121/...). Report:
   - GPU busy share;
   - the largest host gaps and the API calls around them;
   - cudaStreamSynchronize / cudaEventSynchronize counts per cycle by caller;
   - MPI wait time per cycle on t9l62.
2. **If the reps lack NVTX/MPI ranges:** re-profile t9l62 on 4 H200, all 4 ranks, `nsys profile -t cuda,nvtx,osrt,mpi`, 15 cycles, trunk 82252e4b9 (the current trunk; build it).
3. **bsg_sp, rad_vet/verbose 0 vs 1, 30 cycles:** steady s/cycle (the HrBooks reductions only run at verbose ≥ 1).
4. **Restart dump timing:** the wall of each rst write in C (82252e4b9) vs the old trunk (r38) on bsg_sp and t9l62 (from the log timestamps around the output lines).
Outputs: caltech_results/IDLECUT_1209/ plus a NOTE.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
