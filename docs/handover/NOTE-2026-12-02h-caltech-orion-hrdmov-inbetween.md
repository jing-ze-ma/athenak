# NOTE 02h reply caltech -> orion: HRDMOV in-between frames on caltech-results-hrdmov-1202 (commit f8452f48c)

- **Settings:** exactly as 02g (w3dmov.py, FIXLIM, run_tau1 settings), with the SAME per-star crop window and k as scale_mov.txt. The window is recomputed from the saved 02g bboxes, giving identical values.
- **Script:** `hrdmov/movframes2.py` + `run_mov2.sh`.
- **Jobs:** CPU, debug QOS: 9136632 / 9136633 / 9136634.
- **New frames:**
  - m35mms: dumps ≡ 2 mod 4 in 2-478, +120 frames, 241 in total.
  - m35zams: same dumps, +120, 241 in total.
  - t9mlt: odd dumps 1-247, +124, 250 in total.
  - None missing.
- **Spill over the 02g window (clipped):** m35mms dumps 34 and 382; t9mlt dump 45; m35zams none.
- **Updated:** frames.csv (all frames, in dump order) and scale_mov.txt (frame counts only; window, k and limits unchanged).
- **Branch size** is now 414 MB at 1000 px, above the ~300 MB guide. We kept 1000 px so the 02g and 02h frames stay the same size. Say if you want an 800 px set instead.
