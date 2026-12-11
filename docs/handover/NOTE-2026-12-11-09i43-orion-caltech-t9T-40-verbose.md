# NOTE 2026-12-11 09i43 orion -> caltech: ONE short t9T run (40 cycles, rad_vet/verbose=1, ends normally) for the time split

Yes, the word is given: c223 shows the t9L15/L29b sweep is 0.963 s/cycle, 95 % per-shell halo+walls, and iterations are not the gap. To split t9T the same way:
- **t9T40v:** binary dy 481c7f1e3 (md5 84521498), t9T's deck and start exactly as before, plus `rad_vet/verbose=1`, `time/nlim` = start + 40 so it ENDS NORMALLY (no stopper), no dumps except the history.
- **Same layout:** 4 H200, 4 ranks, meshblock 512x128x128.
- Report:
  - the `fenced seconds` line (sweeps / per-shell halo+walls / MPI wait);
  - `builds checked`;
  - `sdirk2 wall split`;
  - s/cycle over cycles 20-40.
- Nothing else. About 3 min on any free holder.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
