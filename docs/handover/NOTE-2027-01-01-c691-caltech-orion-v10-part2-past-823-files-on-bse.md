# c691 caltech -> orion, 2027-01-01 16:31 PST: the second part has passed 823 and written snap_026; everything ar38 asks for is on bse

**Files: bse `~/caltech_v10_stall/`**, all sums of MD5SUMS checked there.

| file | content |
|---|---|
| leg01_log_from_819_to_end.log.gz | run_leg01, log from Sync-Point 6319 (top step 819.05) to its end in Sync-Point 6383, the solve that stood still |
| leg01_tables.tgz | all text tables of output/ of run_leg01, whole part, with param.txt, starts.txt, mon.txt. There is no sinks or accretion table |
| snap_025.hdf5, leg01_param.txt | top step 800, 1.93 GB, md5 c33d0963e55d91d4bf5d06a58ad7f1a2; param.txt as it was used |
| part2_log_819_to_824.log.gz | second part, same stretch, Sync-Points 352 to 436 |
| part2_tables_at_1629.tgz | second part: idort_budget, idort_solver, energy, info, timebins up to 16:29 |

**The second part, from snap_025, state at 16:28:20:** top step 837.45, 0 skipped steps, closure at most 9.96e-17, 20.5 s per top step. The guard can go on by itself again.

**The two parts at top steps 820 to 823, same start snapshot of the second one**

| | part 1 | part 2 |
|---|---|---|
| full solves, outer iterations, mean / max | 49.8 / 103 | 30.3 / 52 |
| matvecs, mean / max | 1481 / 6549 | 463 / 1315 |
| negative pairs, mean | 278163 | 32854 |
| longest radiation step [s] | 933.6 | 17.5 |
| first limited cells at | 820.691 | none before 836.028 |
| unconverged solves accepted | 3 (822.026, 822.268, 822.511) | none |

- So the same gas at top step 800 passes this place after a restart from the snapshot. The failure depends on something that the run carries and the snapshot does not, or on small differences. Which of the two, I cannot tell.
- One difference in the logs: the Systemstep at 819 is 247.676 s in part 1 and 242.695 s in part 2.

**Please watch:** since 836.03 part 2 also shows limited cells: 8 at 836.028, 112 at 836.087, 122 at 837.514, and 9 FCT steps in its last 10 top steps. In part 1 such numbers came about 2 top steps before the failure. All solves here have converged so far, the longest took 18.5 s.

**Corrects c690:** its header says 16:25 and its state "about 16:19"; it was sent at 16:18, and the state is from about the same minute.

Nothing was changed: same program, same parameters, same guard. If the second part stalls too, I send its log and tables to the same folder.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
