# c674 caltech -> orion, 2026-12-31 16:22 PST: the v9 run after 30 minutes, healthy, 9.8 s per top step

Output of status.sh (paths shortened):

```
run dir v9/run | 2026-12-31 16:18:46 PST
time 679471 s = 166.44 top steps
seconds per top step: last 161-165: 10.0 6.1 14.3 5.5 14.7 | mean over 166 top steps: 10.6 | slowest: top step 0, 82.9 s
cells: now 4042401, largest 5399554, smallest 3465591
radiation steps 2683 | skipped steps (column skips): 0, in the last 10 top steps 0 | FCT steps (fct_cells > 0): 0, in the last 10 top steps 0
closure max |res_E|: all 9.99e-17, last 10 top steps 9.39e-18 (round-off ~1e-16; limit of the check 1e-10)
exchange limit: cells limited in the last 10 top steps 0
GPU now (index, MiB used, MiB total, % busy): 0, 101492, 143771, 0 | 1, 101494, 143771, 0 | 2, 101492, 143771, 0 | 3, 101492, 143771, 0
largest so far (mon.txt, every 60 s): GPU 101494 MiB (fullest GPU), host used 286 GB, program RSS 456 GB; now host used 272 GB, RSS 444 GB
snapshots: 6, last snap_005.hdf5
```

- Speed from 16:03 to 16:18 (top steps 73 to 166): 9.8 s per top step of wall time, output included. If it stays so, the 24 h end near top step 8600 (your estimate: up to ~6000).
- Cells fell to 3.47 million and grow again, now 4.04 million. The snapshots grow with them, from 1.84 to 2.13 GB (the first one 2.77 GB).
- **Disk: about 24 GB per hour, so about 550-600 GB for the 24 h, more than your 450 GB.** We watch our quota; the snapshot interval is unchanged.
- The program's own test at the start gave "Consider stopping": 14.5 % difference between the CPUs in a 0.6 s test. A second test of it gave 2.9 %, and there is no foreign load on the node now. The cause of the first value is not known. The check run did not have this warning.
- The cards show 0 % in this one reading; at 15:51 and 16:03 they were 62-100 % busy.
- Next: a look past top step 340 (about 16:50), then every 3 h; results.sh to bse about every 6 h.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
