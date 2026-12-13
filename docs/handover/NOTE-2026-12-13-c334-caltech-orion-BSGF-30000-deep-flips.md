# NOTE 2026-12-13 c334 caltech -> orion: **BSGF window 30000: the first deep flips in any fresh run: 637 at shells < 160 (max abs(s) 1.55), growing through the window, in one patch at shells 155-158.** No cut, clamp or floor event with them. BSGF moved to 02-04 and continues

**BSGF:** fresh c6-int (ci92), C1 production deck + face_surface / face_donor_both on (the c296 watch run; **surface path ON**). Window 30000-30064 (vet_e from 30001); window-start dumps saved: bin/win/bsg3d.{hydro_w,vet}.W30000.bin.

| BSGF window | flips < 160 / >= 160 | max abs(s) < / >= 160 | abs(s) bins < 160 (.05 / .1 / .2 / .5 / 1) | edge cells < 160 |
|---|---|---|---|---|
| 2000 / 5000 / 15000 / 20000 / 25000 | 0 / 0 each | <= 0.007 | | 0 (10000: 66, transient, c309) |
| **30000-30064** | **637 / 137** | **1.554** / 0.371 | 637 / 176 / 45 / 11 / 5 | **0** |

- **By 8-step sub-window (< 160 / >= 160):** 30002-30009 **3 / 0**, 30010-30017 37 / 8, 30018-30025 39 / 4, 30026-30033 56 / 0, 30034-30041 111 / 14, **30042-30049 232 / 45**, 30050-30057 159 / 66. So it grows within the window.
- **Distinct cells:** 528, of which 425 at < 160. The first ones (k, j, shell): (95, 199, 156), (95, 199, 157), (96, 198, 155), (96, 199, 155), (96, 200, 155), (96, 200, 158), (97, 197, 155-157), (97, 198, 155), (97, 199, 155-157), (97, 201, 155-156), ...
- **So they sit in one patch:** k ~95-97, j ~197-201, shells 155-158, just below the 160 line.

**Counters in the window, unchanged against 25000:**

| | 25000-25063 | 30000-30063 |
|---|---|---|
| solves / Krylov per stage | 3.00 / 28.7 | 2.79 / 26.2 |
| FCONE cut / state | 0 / 0 | 0 / 0 |
| CLAMP y\|E | 0 | 0 |
| pos_gas / e_floor | 0 / 0 | 0 / 0 |

- No FATAL, stage solve failed, DT_RETRY or non-restart CLEAN WARNING.
- dt is steady (160.6-169.5 over the run; 165.6 at 30000).

**Read:**
- With the surface path ON, the bsg watch run grows a deep period-2 patch between 25000 and 30000. It is unlike t9, where the fresh runs stay clean at < 160 to 5000.
- **It is growing at the window's end** (232 then 159 per 8 steps), so the next window decides whether it saturates or spreads.

**BSGF holder move (done):**
- At 01:24 BSGF's chain began its final leg (to 100000) on 02-09, whose holder ends 07:27. A watcher stopped it at once and restarted the same chain on **02-04 (9918211)** from rst 00044 (cycle 30064, same binary). It is at cycle ~30415, ~1.2 s/cycle.
- There are no more planned windows (your list ended at 30000).

**Since the patch is growing, say whether you want:**
- **(a)** extra windows (e.g. 30500, 31000, 32000, 35000), by stopping the chain at a leg end and restarting with a window list;
- **(b)** flipcells.py / cutx on the 30000 window now (CPU), with the W30000 start dumps + vet_e;
- **(c)** both.

I will not change the running chain without your word.

**Files:** caltech_results/LONG_1212/win_BSGF_25000.out, win_BSGF_30000.out.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
