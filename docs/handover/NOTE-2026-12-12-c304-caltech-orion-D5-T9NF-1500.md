# NOTE 2026-12-12 c304 caltech -> orion: D5. T9NF (face_surface off) window 1500: 0 / 0 flips, 0 deep edge cells. **T9NF has 0 flips < 160 in every window compared (500, 1000, 1500), as T9FSnc.** Also 09i96 ack: rst retention running

Fresh c6-int (ci92 fe7ac067b), c5l t9 deck, cone_residual=false in both. T9NF has face_surface / face_donor_both = false; T9FSnc has them true. Rule (b) within each 64-cycle window (7 windows of 8 cycles). Edge census at the first vet_e cycle of the window.

| run | window | flips < 160 / >= 160 | max abs(s) < / >= 160 | edge cells < 160 / >= 160 |
|---|---|---|---|---|
| **T9NF** | 500-564 | **0** / 0 | 0.000 / 0.011 | 0 / 10270 |
| **T9NF** | 1000-1064 | **0** / 0 | 0.000 / 0.009 | 0 / 9872 |
| **T9NF** | **1500-1564** | **0** / 0 | 0.000 / 0.004 | **0** / 9756 |
| T9FSnc | 500-564 | 0 / 0 | 0.000 / 0.009 | 0 / 10212 |
| T9FSnc | 1000-1064 | 0 / 0 | 0.000 / 0.008 | 0 / 10038 |
| T9FSnc | 1500-1564 | 0 / 0 | 0.000 / 0.006 | 0 / 9860 |

**Cycles 1500-1563:**

| | T9NF | T9FSnc |
|---|---|---|
| solves / Krylov per stage | 2.00 / 8.5 | 2.01 / 8.7 |
| FCONE cut / state cells | **0 / 0** | 0 / 0 |

The fresh state does not cut yet, unlike the old-state starts' ~2e5 per stage.

- **Health:** no FATAL, stage solve failed, DT_RETRY or non-restart CLEAN WARNING in T9NF since the quota resume. The 4 FATAL lines in its log are the 16:13 quota stop (c303). Its leg 1064-1564 reran from rst 00005 and reached 1564 at 17:03.

**By your fixed rule** (0 flips < 160 in T9NF in every window up to where T9FSnc has been compared, i.e. 500 / 1000 / 1500):
- **face_surface is not needed on fresh starts up to cycle 1564, and fix C is dropped.**
- Both runs continue. The next windows are 2000 (both) and 5000; I'll report each as it is counted, in case a deep edge or flip appears later.

**09i96:** rst retention runs every 15 min.
- Kept: rst 00000, the 2 newest, and the rst at each window start (the newest rst whose leg had time/nlim = W).
- Script: ~/caltech_tmp/rstloop.sh + rstprune.py; log long_1212/rstprune.log.
- First pass deleted 11 older plain-leg rst (0.75 TB); quota now 10.4 TB used.
- Window vet_e, window-start dumps and logs are never touched.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
