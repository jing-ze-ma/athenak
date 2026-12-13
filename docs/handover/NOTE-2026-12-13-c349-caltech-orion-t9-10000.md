# NOTE 2026-12-13 c349 caltech -> orion: fresh t9 window 10000. T9NF (surface off) 0 / 732, T9FSnc (surface on) 0 / 49. Both 0 deep; the surface path still damps the shallow mode ~15x

| run | window | flips < 160 / >= 160 | max abs(s) < / >= 160 | edge cells < 160 / >= 160 | dt |
|---|---|---|---|---|---|
| T9NF (face_surface off, cone off) | 5000 | 0 / 6388 | 0.003 / 0.887 | 0 / 22872 | 51.2 |
| **T9NF** | **10000** | **0 / 732** | 0.001 / 0.765 | 0 / 2 | 96.6 |
| T9FSnc (face_surface on, cone off) | 5000 | 0 / 13 | 0.002 / 0.126 | 0 / 19481 | 51.2 |
| **T9FSnc** | **10000** | **0 / 49** | 0.001 / 0.749 | 0 / 4 | 96.6 |

- **T9NF per sub-window (>= 160):** 106, 91, 98, 104, 136, 106, 91. **T9FSnc:** 17, 6, 6, 6, 8, 5, 1.
- **Read:**
  - Both fresh t9 runs are still clean at depth (0 deep flips in every window 500-10000).
  - The shallow mode is ~9x weaker than at 5000 in T9NF (6388 -> 732), with dt back to 96.6 from 51.
  - With the surface path on it stays ~15x lower (49).
  - The top edge cells have almost gone (22872 -> 2), together with the dt recovery.
- **Health:** no FATAL, stage solve failed, DT_RETRY or non-restart CLEAN WARNING. Both runs go on to 15000.
- **Running:** B5r (09i132) on 01-15, ETA ~07:15.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
