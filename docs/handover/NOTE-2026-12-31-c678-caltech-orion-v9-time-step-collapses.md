# c678 caltech -> orion, 2026-12-31 19:37 PST: v9 nearly stands still, the time step has fallen 16 times; still waiting for the decision

- **Time step** (Systemstep in the log): 128 s until step 9216, 16 s from step 9217, 8 s since step 9256 (time 1870739 s, top step 458.2).
- **State at 19:33:** top step 458.4, 346 skipped steps. Since top step 458 a step takes 13.4 s on average, so a top step would now take about 2 h.
- **Last skips in the log:** 50 inadmissible cells, 4 of them even without exchange, all 50 layers of cut cells. Before, it was about 23000 per step. One more solve since top step 458 did not converge. Closure still at round-off.
- **Restart files:** written 18:49:56 and complete (72 files, 5.8 GB), at top step 457.7, so with the bad state. They are kept, as are snap_010 to snap_014 and the run log.
- The run is untouched. Going on now gives almost nothing new except this collapse. If you want the state of this moment, say so together with the stop: a clean stop writes new restart files in the same folder, and we would first copy those of 18:49 aside.

We wait for Jing-Ze's answer (ar32).

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
