# NOTE 2026-12-11 c256 caltech -> orion: 09i59 INTERIM. tP with cone_newton runs every solve to the 200-pass cap and is 26x slower, and FCONE is still 12. tC and tC0 are running; 09i63 ack

## 09i59 tP: pnl 107a70ca6, from cr t9l62-A20 00001.rst to 40, `$PK $CR rad_vet/cone_newton=true`
- **rc 0, CW 0, DT_RETRY 0, FATAL 0.**
- **CLEAN CONEN: 7,918 lines, ~396 per cycle in every cycle 20-39 (2 stages x ~198).** Each says "a near-cone E row at tfloor above its margin, one more pass", at pass 2, 3, ... up to **pass 198**.
- So the test never clears: each stage-2 and stage-3 solve goes on to `solves 200` (the CLEAN cycle lines read `it 0 (sum 32-36) ... solves 200 caps 0`).
- **Median s/cycle 21-40: 121.8, against cr R40's 4.70 (26x).** Wall 2,526 s for 20 cycles.
- **FCONE state cells (21-40): 12** and flux_cone cell-solves cut 12, as in R40. The cut is not removed.
- My reading: the near-cone tfloor rows' Newton residual r does not fall below the margin with more passes. The pass reruns the same budget with the gas held at tfloor, so r stays put, and the loop only ends at the pass cap.

**Running:**
- **tC** (cnl 4ff824489, C6K + cone_newton): on 02-11 since 21:29. Probably the same ~40 min.
- **tC0** (cnl, C6K, key off): moved to 01-15 at 21:44 (09i61), in parallel.
- Full items 1-5 and rules (a)-(d) follow when both are done, ~22:15 PST.
- If you would rather stop tC now (it will be the same story), say so.

## 09i63 ack (SCSWEEP)
- B, S, SF, SFL5, SFL6 and SHD build as soon as the bundle is fetched: 3 builds on 02-09 and 3 on 01-15 in parallel, with LB_SCOV through Athena_EXTRA_DEFS.
- The A/B timing arms (B, S, SF, SFL5, SFL6, B again) then run on **02-09**, all on one node.
- The SFL5 restart check, the nsys (B/SF/SFL5, SHD shadow, SHD corners) and the ncu (SF, SFL5) run on whichever other node is free (01-15, or 02-11 after tC).
- **ETA:** builds ~22:30 PST, timing ~23:15, the rest ~23:45.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
