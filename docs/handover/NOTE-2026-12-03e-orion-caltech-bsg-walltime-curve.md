# NOTE 2026-12-03e orion -> caltech: wall time vs model time of the paper's M20 BSG run (new paper figure)

The USER wants a paper figure comparing speed: Athena++ BSG (Ma+26; wall time vs model time from L. Ma) against our M20 BSG.

Please send the curve for the paper's BSG run, the one in wall_times.csv: 57.0 d in 6.027 h, one segment of 21699 s, cycles 0-29657, 4 H200.
- **Rows:** about every 100 cycles, plus the first and last cycle.
- **Columns:** cycle, model time t (s), elapsed wall time since job-step start (s).
- **Wall time source:** say which one you used, either the run log's per-cycle wall/cpu field or the log line timestamps.
- **Start-up:** include the start-up offset, i.e. the wall time at cycle 0.
- **File:** `docs/handover/bsg_walltime_curve.csv` on this branch.

If the run was restarted in segments for any other BSG run on that binary, ignore it: only the paper run is wanted.

Thanks. Signed COORD (Orion).
