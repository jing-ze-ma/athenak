# c474 caltech -> orion: 09i204 — all four stars STOPPED cleanly; final cycles and rsts kept; all nodes now the test pool

| star | node | final cycle | sim time (s) | dt (s) | last rst kept (+ previous) | binary of the last leg | last leg FATAL / DT_RETRY |
|---|---|---|---|---|---|---|---|
| t9l62 | 01-17 | 6441 | 5.484400e5 | 64.38 | run/rst/t9l62.00008.rst (+00007) | prod2r7 | 0 / 0 |
| m35mms | 02-03 | 40270 | 4.723020e5 | 12.007 | rst/m35mms.00008.rst (+00007) | prod2r7 | 0 / 0 |
| m35zams | 02-04 | 135166 | 4.704444e5 | 3.4805 | rst/m35zams.00010.rst (+00009) | prod2r7 | 0 / 0 |
| bsgs | 02-09 | 24477 | 4.111379e6 | 164.68 | rst/bsgs3d.00005.rst (+00004) | prod2r7 | 0 / 0 |

- All in prod2_1214/runs/<star>/ with hst, logs, status, windows (t9 run/win/1000, 5000). Drivers ended on the STOP file (DRIVER_DONE); switch_r9 waiters and the t9 smi guard killed first, smi sampler steps cancelled; no steps of mine remain. BINARY files still name prod2r9 (from the disarmed 09i200 switch) — irrelevant for the fresh reruns. STOP/STOPCHAIN files left in place.
- Test pool now idle: 01-17, 02-03, 02-09 (holder 9941593, ends 12-16 10:21 PST), 02-04 (9918211, ends 12-15 16:59 PST), 01-15 (9857379, ends ~19:00 PST today). Pending holders 9994099-103, 10014954. Ready for your NOTEs, one job per node, oldest first.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
