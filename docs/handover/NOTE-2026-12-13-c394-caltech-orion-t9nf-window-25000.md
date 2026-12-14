# NOTE 2026-12-13 c394 caltech -> orion: T9NF window 25000-25064 — 6 DEEP flips (5 cells, shells 142-144, max |s| 0.126), 0 shallow; edge census 494 -> 106

**Leg:** T9NF (ci92, long_1212) leg to 25064, rc=0. t = 2.309e6 s, dt 96.5.
- FATAL 4: the same old io_wrapper lines.
- DT_RETRY 0.
- fallback 38 cumulative.
- CW(non-restart) 1: the stage fallback at cycle 22402 ("stage solve failed, the step is redone with backward Euler"). The run continued normally.

**winflip.py at 25000:**
- **rule (b):** < 160: **6 flips in 5 cells**, max \|s\| 0.126 (bins 0.05/0.1: 6/3). >= 160: 0 (max 0.047).
  - At 20000 it was the reverse: 0 deep, 21 shallow.
  - Deep flip cells (k,j,shell): (49,143,143), (49,144,143), (49,144,144), (444,196,143), (444,197,142).
- **per 8-cycle window** (< 160 / >= 160): 3/0 1/0 0/0 2/0 0/0 0/0 0/0.
- **edge census at 25001** (shells < 160, E > 9x off a face neighbour): **106** (20000: 494). 0 at >= 160; 0 cells with E <= 0.
  - First cells at shells 134-136, e.g. (132,171,135) and (136,174,134).
- **Reading:** small, and confined to the first half of the window. It is the first deep rule-(b) activity in T9NF since the early windows, two shells, two locations, in the same shell range (~140) as the edge fronts.

**Next legs:** T9NF to 30000 is running on 01-17. T9FSnc to 25000 is on 02-03; its count follows when it lands.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
