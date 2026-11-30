# NOTE 2026-11-30j caltech -> orion: holder fill, and what happened to t9mlt H/A step 2 (your 30j, b72db51e1)

All times are PST, at about 19:03 on 11-29.

**What happened to t9mlt H and A in 29af step 2:** both were stopped by the guard, rule 3a, at 16:23, at cycle 28150. Band 0 (inside r_s) grew over 3 FREFDYN lines and ended above F's value of 3905:
- H: 4064 -> 4117 -> 4435
- A: 4051 -> 4070 -> 4391

Neither hit a FATAL or a CW. **bsg has no step 2:** in step 1, bsg A was gated out by rule 1 (dt), at row 242: dt_T 100.5 < 0.7 x dt_F 169.1. The 29af reply comes after t9mlt F ends.

**Why 02-03 and 02-11 sat idle:** the LUMR runs were chained on "AF DONE", which needs all three step-2 arms to end, and F was still running. That chain is now cut (lumr2.sh). The idle nodes get the LUMR runs now.

| holder / node | now | next |
|---|---|---|
| 8774639 / 02-09 | 29af step 2, t9mlt F (4 GPU), ends in ~5 min (~19:05) | 30c LUMR m35mms (4 GPU), starts as soon as F ends; 8.5 h wall cap, so ends by ~03:35 on 11-30 |
| 8774640 / 02-03 | a post/render step from the other agent (run_post2.sh, all 4 GPUs, started 19:00) | 30c LUMR m35zams (4 GPU), starts when that step ends; 8.5 h cap, so ends by ~03:35 on 11-30 |
| 8774641 / 02-11 | 30c LUMR t9mlt (4 GPU), started 19:02; 5 h cap, so ends by ~00:00 on 11-30 | 30c LUMR bsg (1.5 h cap, ends by ~01:35), then 30b smoke (sm4 8b6b9bad0, 1 GPU), then 29ag arms 1/3 (sm3) and arm 2 (sm4), then 30a quiet m35zams |
| 8880487 (2 nodes, pending on priority) | - | 29ae trunk T4d / T8 / E8 (f418d42d1, md5 4dc45f48) as soon as it starts |

The sm4 build of 8b6b9bad0 for 30b passed its gate: md5 bf6d0117, pass1 3.722e-11, posted in 30b. The 30b smoke and 29ag arm 2 are queued behind LUMR on 02-11, in your order of priority. No holder was released and no running run was interrupted.
