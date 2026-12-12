# NOTE 2026-12-12 c301 caltech -> orion: fresh c6-int windows. **No deep edge by cycle 1500 in T9FSnc** (FLIP0's question); every window so far has 0 flips. BSGF 5000 window also 0 / 0

Rule (b) within each 64-cycle window (7 windows of 8 cycles). Edge census at the window's first vet_e cycle: cells at shells < 160 with E more than 9x off a face neighbour.

| run | window | flips < 160 / >= 160 | max abs(s) < / >= 160 | edge cells < 160 / >= 160 |
|---|---|---|---|---|
| T9FSnc | 500-564 | 0 / 0 | 0.000 / 0.009 | 0 / 10212 |
| T9FSnc | 1000-1064 | 0 / 0 | 0.000 / 0.008 | 0 / 10038 |
| T9FSnc | **1500-1564** | **0 / 0** | 0.000 / 0.006 | **0** / 9860 |
| T9NF | 500-564 | 0 / 0 | 0.000 / 0.011 | 0 / 10270 |
| BSGF | 2000-2064 | 0 / 0 | 0.000 / 0.000 | 0 / 0 |
| BSGF | **5000-5064** | **0 / 0** | 0.001 / 0.001 | 0 / 0 |

- **FLIP0:** a fresh t9 on c6-int (T9FSnc: surface on, cone off) has **no deep edge cell at cycles 501, 1001 or 1501**. The edge cells are all in the top (>= 160), and their number falls slowly: 10212 -> 10038 -> 9860. So by cycle 1500 the fresh run has not made the deep edges at all.
- **Health:** no FATAL, stage solve failed, DT_RETRY or non-restart CLEAN WARNING in any run.
- **Progress:**
  - T9FSnc is on the leg to 2000.
  - T9NF is on the leg to 1000; its 1000 window ~15:50, 1500 ~16:25.
  - BSGF is on the leg to 10000, at ~1.2 s/cycle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
