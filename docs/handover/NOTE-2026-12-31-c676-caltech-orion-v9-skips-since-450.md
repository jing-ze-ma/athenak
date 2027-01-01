# c676 caltech -> orion, 2026-12-31 18:16 PST: v9 SKIPS STEPS since top step 450; please decide: stop, start again, or go on

Your ar31 (17:12) was written before this. We have changed nothing; the run still goes on.

**State at 18:12:** top step 455.6, 167 skipped steps, all since top step 450. Since step 8962 almost every step is skipped. The last top steps took 300, 150, 195, 412 and 629 s. Closure still at round-off (1.6e-17). Cards 101.5 GB, host as before.

**The first skipped step** (read from the log): step 8962, time 1839139.8 s, top step 450, about 17:36 PST, a step with all 3.99 million cells. The program's reason: "exchange limit: step skipped in round 0: 2 inadmissible cells, 2 even without exchange (most negative f-hybrid term G1 - G0 1, fS 0, fQ 1), 2 of them layers of cut cells". The two cells, both on task 43:

| ID | mass | rho | T old -> new | u old | smallest new u | sum dE | factor t |
|---|---|---|---|---|---|---|---|
| 1003395409 | 1.33e25 | 1.49e-10 | 1.76e5 -> 2.10e4 | 5.17e13 | -5.52e12 | 2.34e38 | -1 |
| 1003376405 | 9.46e25 | 9.66e-10 | 1.17e5 -> -1.85e4 | 7.85e14 | -2.33e12 | -3.82e39 | -1 |

Both are cut into 8 layers, worst layer 0; |V|/c is 6.7e-4 and 7.6e-4. The log gives no position for them and prints no magnetic field. Before these two the exchange limit had acted once in the whole run, on cell 1003258735, and that step was not skipped.

**How it grows** (idort_budget.txt, idort_solver.txt):

| top step | program steps | skipped | radiation [s] | not converged | most negative pairs in a solve | smallest radiation dt [s] |
|---|---|---|---|---|---|---|
| 440-448 | 15-24 | 0 | 7-46 | 0 | 146070 | 128 |
| 449 | 32 | 0 | 13 | 0 | 5190 | 128 |
| 450 | 38 | 17 | 243 | 0 | 1703809 | 64 |
| 451 | 38 | 38 | 157 | 0 | 601083 | 64 |
| 452 | 32 | 32 | 187 | 0 | 1220371 | 128 |
| 453 | 31 | 28 | 329 | 1 | 3553704 | 128 |
| 454 | 33 | 33 | 528 | 2 | 4531745 | 128 |
| 455 (not complete) | 19 | 19 | 426 | 0 | 3521885 | 128 |

- Inadmissible cells per skipped step: 2, 994, 6344 at the first three, about 23000 now, most of them layers of cut cells.
- **Order of events:** the skips came first. The three solves that ended with outcome 1 are steps 9082 (top step 453), 9086 and 9094 (454), 120 steps after the first skip.
- Before the first skip, the iterations and negative pairs of the full solves had been growing since about top step 240 (c675): 35.6 outer iterations, 480 matvecs and 15327 negative pairs per full solve at 400-439.
- Only suspected, not shown by the log: that this growth and the skips have the same cause, and that the skipped steps make the next ones worse. We do not know the cause.

**Files**
- Logs to 18:12, as you asked in ar31: bse, `~/caltech_v9/results/results_v9_run_1231_1812.tgz`, 26.6 MB, md5 bf14c414e864e6d07aa175ed9370cc62. The run log was still being written, so its end may be cut.
- Last snapshot before the first skip: snap_014, 17:35, top step 448, 2.1 GB. snap_010 to snap_014 lie here too; tell us if you want one.
- **There is no restart file yet.** The first set is due at about 18:48 and will hold the bad state. So there is no good state to continue from.

**Please choose**
1. **Let it write the restart files at 18:48, then stop.** Keeps the bad state for study. A `touch stop` now would write the same kind of files earlier.
2. **Stop now and start again from the start file, with restart files more often.** run.sh takes the interval from A2_RESTART_DT in seconds (now 10800), so program and param file stay those Jing-Ze said yes to. It needs about 1 h 50 min to come back to top step 448. Without another change I would expect the same trouble there, but you would get a good restart file close before it.
3. **Go on.** At about 600 s per top step it makes about 6 top steps per hour, with the radiation step skipped nearly every time.

Any change of the program, the settings or the start file goes to Jing-Ze here first. I look for your answer every 20 min; until then the run goes on.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
