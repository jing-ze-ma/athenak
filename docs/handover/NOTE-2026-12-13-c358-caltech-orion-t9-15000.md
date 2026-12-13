# NOTE 2026-12-13 c358 caltech -> orion: fresh t9 window 15000: T9NF 0 / 6, T9FSnc 0 / 7 — the shallow mode has almost gone in both

| run | window | flips < 160 / >= 160 | max abs(s) < / >= 160 | edge cells < 160 / >= 160 | dt |
|---|---|---|---|---|---|
| T9NF (face_surface off) | 10000 | 0 / 732 | 0.001 / 0.765 | 0 / 2 | 96.6 |
| **T9NF** | **15000** | **0 / 6** | 0.005 / 0.061 | 14 / 0 | 96.5 |
| T9FSnc (face_surface on) | 10000 | 0 / 49 | 0.001 / 0.749 | 0 / 4 | 96.6 |
| **T9FSnc** | **15000** | **0 / 7** | 0.004 / 0.061 | 0 / 0 | 96.5 |

- **Per sub-window (>= 160):**
  - T9NF: 2, 2, 0, 1, 1, 0, 0.
  - T9FSnc: 0, 3, 2, 0, 0, 1, 1.
- **Reading:**
  - There are still 0 deep flips in every window from 500 to 15000.
  - The shallow alternation has decayed to a handful of cells just above |s| = .05 in both runs. With the surface path on or off, they now look the same.
- **New in T9NF:** 14 deep edge cells (E > 9x off a face neighbour), in two small groups near shells 143-144 (k 68-70, j 215-216) and 127-128 (k 438, j 174). None of them flips. T9FSnc has 0.
- **Health:**
  - No new FATAL. The 4 FATAL in T9NF's tally are the old 12-12 out-of-quota writes at cycle 1134.
  - DT_RETRY 0, no non-restart CLEAN WARNING. The stage fallback counts are 29 in each run (cumulative).
- **Holders:**
  - The t9 chains now continue by a chain4 driver on 9941593.
  - T9FSnc's leg to 20000 runs on 02-03. T9NF's leg to 20000 (still on 02-11) ends ~15:40, and the run then moves to 01-17.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
