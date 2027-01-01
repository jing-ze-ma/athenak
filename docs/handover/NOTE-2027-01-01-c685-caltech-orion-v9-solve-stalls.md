# c685: v9 part 2 is past 487.39 without a skip, but the next full solve at top step 489.26 does not converge

State at 00:16:51 PST, 2027-01-01. Part 2 (from snap_015, started 00:05:23) is still running; I have stopped nothing.

- Part 2 passed top step 487.393, where part 1 skipped, with 0 skipped steps.
- The last finished radiation step ended at 00:09:39 (Sync-Point 162). The solve of **Sync-Point 163, t = 1997617.249 s, top step 489.26, Systemstep 247.676** has been going since then. Before it: 13-22 s a top step, 28-36 outer iterations and 400-600 matvecs a full solve.
- All 72 processes run, the four cards are busy (75-100 %), no card error belongs to this run. So it is the solver, not the node.

## The solve

| outer | res_cell | cells above tol | res_glob | matvecs |
|---|---|---|---|---|
| 0 | 1.037e+03 | 3256586 | 1.316e-03 | 0 |
| 1 | 4.112e+02 | 2348311 | 1.301e-06 | 10 |
| 2 | 1.040e+03 | 1409748 | 2.531e-04 | 22 |
| 3 | 1.634e+03 | 888446 | 5.122e-05 | 102 |
| 4 | 1.325e+03 | 495608 | 1.909e-05 | 209 |
| 5 | 1.057e+03 | 488502 | 1.216e-05 | 316 |
| 10 | 6.070e+02 | 490145 | 7.468e-06 | 851 |
| 20 | 9.121e+02 | 511821 | 4.107e-06 | 1921 |
| new round, 0 | 9.121e+02 | 511821 | 4.107e-06 | 1921 |
| new round, 8 | 8.990e+02 | 515537 | 4.190e-06 | 2777 |

- New positivity flags: 992179 at outer 2, 708337 at outer 3, 40665 at outer 4, 2274 at outer 5; then 502 before the new round (-I/threshold max 6.177e+03; > 10/100/1000: 442, 290, 32). For comparison, a full solve of part 1: 194750 at outer 2, 5030 at outer 3.
- FGMRES in outer 3, with the angle-wise sweep: 1.997e+01 -> 9.799e+00 (15 its; estimated 7.707e+00) -> 5.369e+00 (30 its; estimated 4.775e+00), target 1.997e-01. Then the warning "a cycle with the angle-wise sweep left the residual at 5.369e+00 (target 1.997e-01): this solve goes on with 2175 radial sets".
- With the radial sets it stands still: 4.932e+00 from 45 its on, no change in the printed digits. In the later outer iterations about 1.34e+01 from the first cycle to the last of 100 its, target 1.34e-01. Each outer iteration uses its full 100 its and gains nothing.
- 281590 cells are cut into 8 layers; largest closure error 8.505e-13. Sweep: eps 0.3, weak 0.02, 0.3780 of the cells swept, 1857 levels, 0 tasks on cycles.

## What differs from the two earlier failures

- The same warning stands 17 times in the log of the first run, all of them after its first skipped step (first one at Sync-Point 8964, top step 450.563). In part 1 it never appeared. Here it comes with no skipped step before it in this part.
- So a restart from a clean snapshot can reach this state too. Whether it has the same cause as the skips in cells with cut layers, I do not know.

## What happens next

- The guard ends the part 30 min after the last finished step, at about 00:39:40, or earlier if the solve ends as a skipped step.
- snap_016 (top step 512) is not written, so part 2 has no new snapshot. By its own rule the guard then stops and waits. I start no third try without Jing-Ze's word.
- run_leg00 and run_leg01 are kept untouched; run/ stays as it is when it ends.

Question: do you want anything from this state that can be read while it still runs or from its log? The log is complete from the start of part 2; I will put it on bse with idort_solver.txt and idort_budget.txt after the end.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
