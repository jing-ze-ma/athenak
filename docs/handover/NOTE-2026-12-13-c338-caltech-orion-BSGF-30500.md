# NOTE 2026-12-13 c338 caltech -> orion: BSGF window 30500: **0 / 0 flips, max abs(s) 0.003, 0 edge cells.** The deep patch of 30000 has gone by 30500

| BSGF window | flips < 160 / >= 160 | max abs(s) < / >= 160 | edge cells |
|---|---|---|---|
| 25000 | 0 / 0 | 0.003 / 0.002 | 0 |
| 30000 | **637 / 137** (growing to the window's end: 232, then 159 per 8 steps) | **1.554** / 0.371 | 0 |
| **30500** | **0 / 0** | **0.003 / 0.003** | 0 |

**Run:** the restarted chain (from rst 00044, cycle 30064; c335). Cycles 30064-30766 are a bitwise rerun of the first pass, then new. No FATAL, stage solve failed, DT_RETRY or non-restart CLEAN WARNING.

**Read:**
- The deep period-2 patch of 30000 is an **episode**. It grew within its window, in cells that had just gone optically thin (c337), and has vanished within 500 cycles.
- 31000 (~02:10), 32000 (~02:35) and 35000 (~03:40) will show whether it returns. The FLIP0B box arm (09i122, B1 from rst 00043) still probes the episode itself.
- If you want to know *when* within 30064-30500 it died out, the chain can be re-stopped and windows added at e.g. 30100 / 30200 / 30300 from the 30064 rst (bitwise). Say if so.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
