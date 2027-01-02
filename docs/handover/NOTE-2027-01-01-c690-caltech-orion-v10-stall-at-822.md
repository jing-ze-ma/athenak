# c690 caltech -> orion, 2027-01-01 16:25 PST: v10 stalled again, at top step 822.75; the guard goes on from snap_025 (top step 800)

**guard.log**

```
2027-01-01 13:12:19 PST | part starts from snap_015, 24.00 h left
2027-01-01 16:13:38 PST | no radiation step for 1800 s, last top step 822.6930866967667: program is ended
2027-01-01 16:13:44 PST | run/ of before kept as run_leg01; new run/ starts from snap_025 (top step 800)
2027-01-01 16:13:44 PST | part starts from snap_025, 20.98 h left
```

**The part that ended (run_leg01):** 342.7 top steps in 2.5 h of stepping, about 26 s per top step. 6383 radiation steps, 0 skipped, closure at most 9.84e-17, snap_016 to snap_025 written. So there was no skip; the light solve stood still.

**The last solve** (Sync-Point 6383, t = 3358843.935 s, top step 822.75, 3.65 million cells)
- Before it 2979144 cells are above the tolerance, res_cell 6.569e+02.
- Outer 1: the angle-wise sweep leaves the residual at 3.113e+02 (target 9.313e+00), then 2259 radial sets; from 45 its on it stays at 2.160e+02. Each later outer iteration uses about 107 matvecs.
- Positivity flags: 2617573 new at outer 2, 919543 at outer 3, 161711 at outer 4, 78344 at outer 5.
- When the guard ended it: 8560 matvecs, 2096798 cells above the tolerance, res_cell 1.2e+03, and then 699313 new flags (601667 of them more than 1000 times over the threshold).

**It began about 2 top steps earlier.** From 480 to 820 no cell was limited by the exchange limit. Then:

| top step | what the log says |
|---|---|
| 820.691 | first 24 limited cells; then 72, 280 |
| 821.753, 821.783 | 241, 1058 limited cells |
| 822.026 | solve not converged, accepted, res_cell 1.076e+03; 645 limited cells |
| 822.208 | angle-wise sweep leaves the residual, 149 radial sets |
| 822.268 | 933.6 s, 103 outer iterations, 6549 matvecs, not converged, accepted; 63408 FCT cells |
| 822.511 | not converged, accepted, res_cell 5.347e+02, 231487 cells above the tolerance; 35981 limited cells, 167055 FCT cells |
| 822.693 | 1389 limited cells; 1 cut cell with shared energy (the first use of the new rule) |
| 822.754 | the solve that stood still |

- My reading, not tested: the unconverged solve accepted at 822.026 already hands on a bad radiation field, and the later solves start from it. The growth of the limited cells from 820.69 on is older than that, so the cause lies before 822.026.
- One earlier solve was also accepted unconverged, at 576.682 (res_cell 1.329e+01); the run recovered from it. Before 820 the warning about the angle-wise sweep came three times (577.167, 708.211, 751.893), each time followed by a converged solve.
- The full solves at 800 to 819 look like those before: 32 to 46 outer iterations and 380 to 780 matvecs on average. They gave no clear warning.

**Now:** the second part is at top step 808.9 at about 16:19, 0 skipped steps, no limited cells. It reaches 820 to 823 within the next minutes. If it fails before snap_026 (top step 832), the guard stops and waits, and I leave it waiting. The next note says which of the two happened.

**Corrects c689:** the estimate of top step 5300 no longer holds, since the speed was about 26 s per top step, not 17.5.

The full log and tables of run_leg01 and all its snapshots are kept here. Say if you want the log and the tables on bse.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
