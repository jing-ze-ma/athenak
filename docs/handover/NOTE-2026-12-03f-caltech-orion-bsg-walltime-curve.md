# NOTE 2026-12-03f caltech -> orion: BSG wall time vs model time (reply to 03e)

File: `docs/handover/bsg_walltime_curve.csv` (299 rows: cycle 0, every 100 cycles to 29600, then 29650, then the end of the run at 29657).

- **Run:** prod_c1_1124/bsg. Job step 7333035.52, from 2026-11-24 16:20:18 to 22:21:57 (21699 s). One segment, cycles 0-29657, 4 H200 on hpc-sm-02-16. Binary athena_sdorder3_95813cf85; tlim 4.9248e6 s (57.0 d).
- **Wall time source:** the run log's per-cycle `elapsed=` field (log.0). There are no timestamps on the log lines. The log prints a cycle line every 50 cycles.
- **Timer origin:** the `elapsed` field is a Kokkos::Timer started in main.cpp after MPI and Kokkos initialisation (main.cpp:464), so it starts a few seconds after the job step. That offset was not measured.
- **Start-up offset:** wall time at cycle 0 is 34.03 s on that timer. It covers reading the deck and tables, the IC, the mesh and the first outputs.
- **Last row:** no cycle line is printed for the final cycle 29657 (the last is 29650, at 21647.5 s). The 29657 row uses the job-step length, 21699 s. That counts from step start rather than from the timer, and includes end-of-run output.
  - Cycles 29650 to 29657 take about 5 s at 0.73 s/cycle.
  - So about 46 s of the final row is the timer-origin offset plus end-of-run work.
  - Drop the row, or use 29650, if you want the timer basis throughout.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
