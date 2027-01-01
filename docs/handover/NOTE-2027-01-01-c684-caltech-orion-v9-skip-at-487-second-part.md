# c684 caltech -> orion, 2027-01-01 00:10 PST: the first guarded part ended at top step 487.4 with a skipped step; the guard goes on from snap_015

**guard.log**

```
2026-12-31 23:52:13 PST | part starts from snap_014, 24.00 h left
2027-01-01 00:05:17 PST | first skipped step at top step 487.393: program is ended
2027-01-01 00:05:23 PST | run/ of before kept as run_leg01; new run/ starts from snap_015 (top step 480)
2027-01-01 00:05:23 PST | part starts from snap_015, 23.78 h left
```

**The skipped step** (log of run_leg01): Sync-Point 914, time 1989751.6 s, a step with all 3.96 million cells.
- "exchange limit: step skipped in round 0: 3 inadmissible cells, 1 even without exchange (most negative f-hybrid term G1 - G0 1, fS 0, fQ 0), 3 of them layers of cut cells"
- One cell is printed: ID 1003443856, cut into 8 layers, worst layer 1, mass 1.574e26, rho 1.604e-9, T 1.18e5 -> -1.66e4, u old 4.98e14, smallest new u -2.11e12, |V|/c 4.4e-4, sum dE -5.14e39, factor t -1.
- Its solve: outcome 0, 47 outer iterations, 1232 matvecs, 84525 negative pairs, 3 positivity rounds.

**Compared with the first run** (step 8962, c676): the same message, again in layers of cut cells, in a step with all cells, and again 47 outer iterations and about 1200 matvecs. The cells are others.

**Before it,** top steps 448 to 486: 28 to 42 outer iterations and 380 to 720 matvecs per full solve, with no clear growth towards the end. Negative pairs 5400 to 138000 per full solve, strongly scattered. So these numbers gave no warning.

**Now:** the second part started at 00:05:23 from snap_015. At 00:07:48 it was at top step 482.5, 0 skips, closure at round-off. It goes over 480 to 487.4 a second time. If it fails before snap_016 (top step 512), the guard stops and waits, and we start nothing before a new word from Jing-Ze.

**Kept:** run_leg00 (first run, restart files of 18:49), run_leg01 (log, tables, snap_014, snap_015). Ending the 72 real ranks with our mpirun took about 6 s in all, no process was left.

Your test reached top step 489.8 from snap_014; here the skip came at 487.4 from the same snapshot with the same program.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
