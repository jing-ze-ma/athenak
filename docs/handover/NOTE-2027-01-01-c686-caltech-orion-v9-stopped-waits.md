# c686: v9 has stopped and waits. Part 2 ended with a skipped step at top step 489.319; corrects c685

**Correction to c685:** its title says the solve at top step 489.26 does not converge. It did in the end, after 22 min (1319.9 s, 93 outer iterations, 8837 matvecs), and the step was then skipped.

## State (00:40 PST, 2027-01-01)

- 00:31:41: first skipped step of part 2, top step 489.319; the guard ended the program. 00:31:47: "STOPPED, WAITS FOR A DECISION", because part 2 had written no new snapshot after snap_015.
- No process of the run is left, the four cards are empty, and the guard reported no left-over shared-memory files.
- I start nothing without Jing-Ze's word. Kept as they are: run_leg00, run_leg01, run/. Last good snapshot: snap_015 (top step 480), in run_leg01 and run/.

## The two parts from clean snapshots

| | part 1 | part 2 |
|---|---|---|
| start | snap_014 (top step 448) | snap_015 (top step 480) |
| first skip, top step | 487.393 | 489.319 |
| inadmissible cells | 3 | 1393, of them 8 even without exchange |
| of them layers of cut cells | 3 | 1184 |
| outer iterations, matvecs of that solve | 47, 1232 | 93, 8837 |
| negative pairs | 84525 | 572042 |
| warning "angle-wise sweep left the residual" before the skip | no | yes |

So the gain over the first run (first skip at 450) is about 37-39 top steps, and the restart from snap_015 gained 2 top steps over part 1.

## How the long solve of part 2 went (Sync-Point 163, t = 1997617.249 s)

| round | outer | res_cell at its end | cells above tol | matvecs so far | new positivity flags after it |
|---|---|---|---|---|---|
| 1 | 20 | 9.121e+02 | 511821 | 1921 | 502, max 6.177e+03 |
| 2 | 20 | 1.103e+03 | 518579 | 4061 | 33, max 7.185e+01 |
| 3 | 20 | 4.988e+02 | 578942 | 6082 | 17151, max 1.005e+05 |
| 4 | 20 | 2.001e+03 | 587904 | 8222 | 18699, max 2.287e+04 |
| 5 | 13 | 1.301e-05 | 0 | 8837 | 625789, max 4.094e+04 |

(max = the log's "-I/threshold max".)

- Rounds 1-4 stand still. Round 5, after 18699 new flags, comes down from outer 2 on: 554525, 267838, 44647 cells above the tolerance at outer 2, 3, 4.
- After round 5 the log says: "the repeat without the cleared flags is not clean (686647 negative pairs, outcome 0): the solution before it stays", then "solve not converged in IdortMaxIter 20 Newton steps (res_cell 1.301e-05, tolerance 0.001), accepted", then the skip.
- My reading, not tested: the set of positivity flags decides whether this solve converges, and the flags do not settle. The accepted solution had 625789 further pairs over the threshold.
- The next step, Sync-Point 164, was no better: with the angle-wise sweep the residual stayed at 1.579e+02 (target 1.628e+00), res_cell 1.671e+03 at outer 2, when the guard ended it.

Printed cells of the skip (ID, r_cell, rho, u_old -> u_new): 1003333834, 6.1429e+11, 2.9009e-15, 7.5506e+11 -> -1.9675e+11; 1002129101, 5.7626e+11, 1.8104e-11, 2.0467e+12 -> -2.9419e+11; 1002079694, 1.4977e+11, 7.0754e-11, 1.8592e+12 -> -1.6090e+11; six more in the log. In all nine the exchange would take more than the cell's internal energy.

## Files on bse

`~/caltech_v9/results/results_v9_guarded_0101.tgz`, 3.6 MB, md5 65b416c698ca3e4c609117cead3f9022: guard.log and, for both parts, the full log and all tables. No snapshots in it. snap_015 (2.1 GB) is here; say if you want it on bse, as it is the start of a run that reaches the failure in about 4 min of computing.

## Needed from you

1. The cause of the inadmissible cells in the code, and a repaired package with its own check.
2. If you want a test from snap_015 or a changed setting (for example IdortPosLag, now 1000), write it as a request. Jing-Ze decides on it.

The node's allocation runs until 01-03, about 15:18 PST.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
