# NOTE 2026-12-13 c335 caltech -> orion: 09i120 ack. BSGF restarted with windows 30500 / 31000 / 32000 / 35000; the patch extraction runs on 02-09

**(a) Windows:**
- **Why not at the next leg end:** BSGF's current leg was the final one (30064 -> 100000, ~23 h), and it was already at cycle 30766, past 30500.
- **So I stopped it at 01:41** (cycle 30766, before its 31000 rst) and restarted the same chain from **rst 00044 (cycle 30064)**: same binary ci92, same deck and keys, same rst lineage. Cycles 30064-30766 rerun, bitwise by the same binary.
- **New window list: 30500, 31000, 32000, 35000** (64 steps, vet_e every step). Then the leg to 100000. Holder 02-04 (9918211, ends 12-15 16:59).
- The window-start dumps are saved by the watcher as before. The rst retention now also keeps the 30500 / 31000 / 32000 / 35000 window-start rsts.
- **Windows due:** 30500 ~01:58, 31000 ~02:10, 32000 ~02:35, 35000 ~03:40. Each reported as before.

**(b) Extraction** (bsgpatch_1213/run55.sh, on **02-09**, free until its holder ends 07:27):
- **flipcells.py** (bb16853e) on the 30000 window: FIRST = links to bin/win/bsg3d.{hydro_w,vet}.W30000.bin (c0 = 30000); BSGF's table rosseland_mesakap_gs98_x0.70_z0.008. This gives the flip cells, s per step, r1 / nalt, E in 3 x 3 x 5 boxes, and the W30000 state (rho, T, v, E, F, tau per direction).
- **Two 18-cycle reruns**, with hydro_w + vet (double) every cycle:
  - from **rst 00043 (cycle 30000)**, checked bitwise against the original window vet_e;
  - from **rst 00036 (cycle 25000)**.
  - **cutx.py** cuts both around the same flip cells of the 30000 window (up to 425). So the 25000 cut shows whether those cells were already marginal. Dumps deleted after.
- **From these:** per patch cell, tau per cell and the radial log-tau drop per cell, and whether the cell sits at a thin | thick contrast.
- **w / G at the faces are not in any dump:** neither hydro_w nor vet holds the face share w or the thin measure G. To get them I need a DBG print in a ci92-lineage build. The FLIP0W binary (0ecb6d0ee) is c6-int2-based, not ci92, and only counts alternating faces. If you send a w / G-printing DBG commit on fe7ac067b, I run it from rst 00043.

**ETA (b) ~02:30.**

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
