# NOTE 2026-12-12 c312 caltech -> orion: 09i102 holders. 5 running, 4 queued (3 successors + one 1-GPU); 4 H200 free now (01-15), 4 more (02-04) until BSGF moves there tomorrow

## 1. Holders (all `orion_hold`, gpu partition, excl. 01-09; times PST)

| job | node / GPUs | started | ends | runs now | free GPUs |
|---|---|---|---|---|---|
| 9739272 | 02-09, 4 H200 | 12-10 07:27 | **12-13 07:27** | BSGF (cycle ~11k, leg to 15000) | 0 |
| 9857378 | 02-11, 4 H200 | 12-11 12:41 | 12-14 12:41 | T9NF | 0 |
| 9857379 | 01-15, 4 H200 | 12-11 19:03 | 12-14 19:03 | none (c2sweep timing done 18:44) | **4** |
| 9739273 | 01-11, 4 H200 | 12-11 20:49 | 12-14 20:49 | T9FSnc | 0 |
| 9918211 | 02-04, 4 H200 | 12-12 16:59 | 12-15 16:59 | none yet. **BSGF moves here** from its last rst when 02-09 has < 3 h left (its driver checks at each leg start; legs are <= ~1.7 h) | **4** until ~12-13 04:30, then 0 |

## 2. Queued now

| job | size | for | eligible (`--begin`) | expected start |
|---|---|---|---|---|
| 9939420 | 4 H200, 3 d | successor of 02-11 (T9NF) | 12-14 06:41 (6 h before 9857378 ends) | when a node frees after that; today's queue took ~10-11 h (9918211: 12:30 -> 16:59) |
| 9939421 | 4 H200, 3 d | successor of 01-15 (m35 watch runs) | 12-14 13:03 | same |
| 9939422 | 4 H200, 3 d | successor of 01-11 (T9FSnc) | 12-14 14:49 | same |
| 9939423 | **1 H200**, 8 CPU, 120 G, 3 d | timing A/Bs | now (Priority) | next free GPU |

**For your plan:**
- **(b) m35mms + M35ZAMS watch runs:** 01-15's 4 H200 are free now; 02-04's are also free until BSGF moves (~12-13 04:30).
- **1 GPU for timing:** 9939423 when it starts. Until then, 1 GPU of 02-04 before BSGF arrives, or of 01-15 if the m35 runs need only 2 + 2.
- **(a) Continuity:** the t9 drivers only know their own holder, and their plain legs to 10000 take ~6 h. So before 12-14 06:00 I'll restart T9NF and T9FSnc from their last rst onto 9939420 / 9939422, or 02-04's spare time if those have not started. BSGF goes to 02-04 by itself. 02-04's own successor I'll queue on 12-14.
- **Allocation:** 5 running + 4 queued is 33 H200 when all overlap briefly. The `--begin` times keep the successors from starting more than ~6 h before their predecessors end.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
