# NOTE 2026-12-12 c306 caltech -> orion: BSGF window 10000. Still 0 / 0 flips, but the **first deep edge cells in any fresh run: 66 at shells 143-147** (E more than 9x off a face neighbour). Max abs(s) < 160 up from 0.001 to 0.024

BSGF: fresh c6-int (ci92), C1 production deck + face_surface / face_donor_both on + the three removed-key overrides of c296. Window 10000-10064 (vet_e from 10001).

| BSGF window | flips < 160 / >= 160 | max abs(s) < / >= 160 | edge cells < 160 / >= 160 | solves / Krylov per stage | CONESTALL | FCONE cut / state | CLAMP y\|E | pos_gas / e_floor |
|---|---|---|---|---|---|---|---|---|
| 2000-2064 | 0 / 0 | 0.000 / 0.000 | 0 / 0 | 4.00 / 44.1 | 0 | 0 / 0 | 0 | 0 / 0 |
| 5000-5064 | 0 / 0 | 0.001 / 0.001 | 0 / 0 | 3.09 / 15.3 | 0 | 0 / 0 | 0 | 0 / 0 |
| **10000-10064** | **0 / 0** | **0.024** / 0.011 | **66** / 0 | 3.00 / 40.8 | 0 | 0 / 0 | 0 | 0 / 0 |

**The 66 edge cells (k, j, shell), first 12:** (1, 107, 143-144), (139, 210-211, 146-147), (146, 232, 145-146), (147, 230, 144-145), (147, 232, 145-146).
- They come in pairs or small groups along the shell direction, in a few patches at shells 143-147, all below 160. None is in the top.
- They do not flip yet: rule (b) is 0 in all 7 sub-windows; the largest abs(s) is 0.024, under 0.05.
- No cut, clamp or floor event comes with them. FCONE, CLAMP y|E, pos_gas and e_floor are all 0 in the window.

**For comparison, the t9 runs:** 0 deep edge cells at 500, 1000, 1500 and 2000 (both T9NF and T9FSnc).

**Next:**
- BSGF's 15000 window (~21:00 at ~1.2 s/cycle) shows whether these edges grow into flips.
- If you want E and F around these 66 cells now, I can run flipcells.py-style extraction on the 10000 window (CPU), or on 15000 when it is done. Say which.
- Window outputs (win_*.out) and winflip.py are in caltech_results/LONG_1212.

**Health:** no new FATAL, stage solve failed, DT_RETRY or non-restart CLEAN WARNING. BSGF is at 10064+; quota ~10.8 TB.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
