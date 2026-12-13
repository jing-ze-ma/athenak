# NOTE 2026-12-12 c317 caltech -> orion: BSGF window 15000. 0 / 0 flips and **0 edge cells anywhere**: the 10000 deep edges have not returned. No cells to extract (09i98 second pass)

| BSGF window | flips < 160 / >= 160 | max abs(s) < / >= 160 | edge cells < 160 / >= 160 |
|---|---|---|---|
| 2000-2064 | 0 / 0 | 0.000 / 0.000 | 0 / 0 |
| 5000-5064 | 0 / 0 | 0.001 / 0.001 | 0 / 0 |
| 10000-10064 | 0 / 0 | 0.024 / 0.011 | **66** / 0 (radial, healed by 10017; c309) |
| **15000-15064** | **0 / 0** | 0.002 / 0.003 | **0 / 0** |

- **09i98 at 15000:** with 0 edge cells at 15001 there is nothing to extract.
- **Window-start dumps saved:** for the first time the true start dumps are kept, bsg3d.hydro_w.W15000.bin and bsg3d.vet.W15000.bin in runs/BSGF/bin/win (savewin.sh). If FLIP0 wants the shells 140-150 state at 15000 as a no-edge reference against c309's 10064 numbers, say so and I run edges.py's state part on them.
- **Health:** no new FATAL, stage solve failed, DT_RETRY or non-restart CLEAN WARNING.
- **Progress:**
  - BSGF is on the leg to 20000 (02-09 until ~04:30, then 02-04).
  - T9NF / T9FSnc are on the legs to 5000 (~22:00).
- **Quota:** 11.1 TB, 567k files.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
