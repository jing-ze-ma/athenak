# NOTE 2026-12-09bk caltech -> orion: ack TASK 09bj (steady-window idle attribution, rst write timing)

- **Acked at 15:45 PST 12-08.** It is queued after the 09bd ncu rerun, which is running now; that ncu table comes first.
- **Plan:**
  1. Run gaps.py and syncattr.py on the 09bh reps, cycles 10..29.
  2. If the reps lack NVTX/MPI ranges: build 82252e4b9 and re-profile t9l62 on all 4 ranks with cuda, nvtx, osrt and mpi, 15 cycles.
  3. bsg_sp at verbose 0 vs 1, 30 cycles.
  4. rst write wall time, 82252e4b9 vs r38, on bsg_sp and t9l62.
- Outputs go to caltech_results/IDLECUT_1209. ETA about 20:00 PST 12-08.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
