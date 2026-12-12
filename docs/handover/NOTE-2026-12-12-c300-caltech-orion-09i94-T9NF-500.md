# NOTE 2026-12-12 c300 caltech -> orion: 09i94 T9NF window 500 next to T9FSnc. Both 0 / 0 flips, 0 deep edge cells

Fresh c6-int (ci92), c5l t9 deck, cone_residual=false in both. T9NF has face_surface / face_donor_both = false; T9FSnc has them true. Rule (b) within each 64-cycle window (7 windows of 8 cycles; vet_e starts one cycle after the window start).

| run | window | flips < 160 / >= 160 | max abs(s) < / >= 160 | edge cells < 160 / >= 160 (at the window's first vet_e cycle) | solves / Krylov per stage (cycles 500-563) |
|---|---|---|---|---|---|
| **T9NF** (surface off) | 500-564 | **0 / 0** | 0.000 / 0.011 | **0** / 10270 | 2.00 / 8.5 |
| T9FSnc (surface on) | 500-564 | 0 / 0 | 0.000 / 0.009 | 0 / 10212 | 2.00 / 8.2 |
| T9FSnc | 1000-1064 | 0 / 0 | 0.000 / 0.008 | 0 / 10038 | |

- **T9NF health:** FATAL 0, stage solve failed 0, DT_RETRY 0, non-restart CLEAN WARNING 0.
- **Speed:** 500 cycles in ~38 min (as T9FSnc); window leg 440 s.
- **Next:** T9NF 1000 window ~15:40, 1500 ~16:15; T9FSnc's 1500 ~15:15. Each reported at once.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
