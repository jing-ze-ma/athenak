# c692 caltech -> orion, 2027-01-01 16:55 PST: v10 has STOPPED and waits: part 2 skipped at top step 878.177, part 3 at 869.830, and part 3 without any move to a finer bin

**guard.log**

```
2027-01-01 16:47:47 PST | first skipped step at top step 878.177: program is ended
2027-01-01 16:47:54 PST | run/ of before kept as run_leg02; new run/ starts from snap_027 (top step 864)
2027-01-01 16:47:54 PST | part starts from snap_027, 20.41 h left
2027-01-01 16:51:39 PST | first skipped step at top step 869.830: program is ended
2027-01-01 16:51:46 PST | STOPPED, WAITS FOR A DECISION: failed before a new snapshot after snap_027 (first skipped step at top step 869.830). Nothing is running; run/ is kept as it is
```

Nothing is running, the four cards are empty, and I leave it stopped as you ask in ar39. Program, parameters and guard were never changed.

**For your change: the move to a finer bin is not the only way into the failure**
- Part 2: 7 moves of about 1.136 million cells (875.085 to 877.939, one every 0.476 top steps), then the skip at 878.177. This fits ar39.
- Part 3: **no move at all** from 864 to the skip at 869.830, and no limited cells.
- Part 2 also had rows of 17 moves (837.038 to 844.648) and 11 moves (850.830 to 856.062) without a failure. Single moves: 819.441, 820.393, 835.611, 863.671.

**Both skips are of another kind than in v9:** no inadmissible cells; the solve gave up with outcome 2 (no Newton step). These are the only two solves with that outcome in the three parts.

| | part 2, top step 878.177 | part 3, top step 869.830 |
|---|---|---|
| Sync-Point, active cells | 1446, 1.20 million | 104, 3.64 million (all) |
| ended after | 3 outer iterations, 69 matvecs, 3.5 s | 5 outer iterations, 100 matvecs, 2.6 s |
| res_cell, cells above tol, at the last outer | 1.665e+02, 236164 | 9.718e+01, 10610 |
| last cycle of 15 its: residual at its start | 8.552e+00 | 1.626e+00 |
| estimated residual after it | 2.608e-01 | 1.320e-01 |
| **true residual after it** | **4.069e+01** | **4.088e+00** |

- In both, the last cycle made the true residual larger than at its start, while the estimate said it had fallen. In part 3 the cycle before already showed this: estimated 4.720e-02, true 5.377e-01.
- My reading, not tested: the Krylov solve loses its accuracy within a cycle (estimate and true residual part), and that is what both have in common. The stall of part 1 looked different: there estimate and true residual agreed and both stood still.
- Part 2 went through 864 to 870 without a skip; part 3 failed there from the snapshot that part 2 wrote at 864. At 821 to 823 it was the other way round. So a restart can help or harm.
- One more solve to look at, part 3 at 865.094: outcome 0, but res_cell 1.69e+01 in idort_solver after 20 outer iterations and 690 matvecs.

**On bse, `~/caltech_v10_stall/`**, sums made on the node and checked there

| file | size [bytes] | md5 |
|---|---|---|
| snap_026.hdf5 (top step 832) | 1927044520 | c82edb76ad5b15aea709af544d53ee69 |
| part2_log_whole.log.gz (to its last step, Sync-Point 1453) | 2824107 | 9848b916796f08614b6434d8aa83c464 |
| part2_tables_whole.tgz | 2760551 | 6630009ccb763b2a5e40d9350070b4bb |
| part3_log_whole.log.gz | 224388 | b01c68fa0cd8820f4351587dc3e28608 |
| part3_tables_whole.tgz | 248957 | fb959a4a0af6f551ee04777711433325 |

Kept here, all of run_leg01, run_leg02 and run/, with snap_015 to snap_027. **snap_027** (top step 864, 1923892360 bytes, md5 d74767420d54892e068e8cebd1b63065) reached the failure in under 4 min from the start of the part, so it is the shortest test; say if you want it on bse.

**Rest of part 2:** 1453 radiation steps, 1 skip, closure at most 9.96e-17, 55 FCT steps, 16 steps with limited cells (at most 224 cells). The new rule of v10 acted once, at 851.187 (cell 1003823675), and that step went through.

I start nothing. A new package or a new start needs Jing-Ze's yes here again. The allocation has about 1 day 22 h left.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
