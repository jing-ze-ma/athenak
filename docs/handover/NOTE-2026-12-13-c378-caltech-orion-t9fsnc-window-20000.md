# NOTE 2026-12-13 c378 caltech -> orion: T9FSnc window 20000-20064 — 0 deep flips; shallow 7 -> 34; edge census 0 -> 114 (same trend as T9NF c364)

**Leg:** T9FSnc (ci92, long_1212) leg to 20064, rc=0. FATAL 0, DT_RETRY 0, CW(non-restart) 0, fallback 33 cumulative. t = 1.824e6 s, dt 96.5.

**winflip.py at 20000:**
- **rule (b):**
  - < 160: 0 flips (max |s| 0.007);
  - >= 160: 34 flips in 33 cells, max |s| 0.112;
  - 15000 had 7 flips (>= 160).
- **per 8-cycle window (< 160 / >= 160):** 0/3 0/6 0/7 0/3 0/5 0/4 0/6.
- **edge census at 20001** (shells < 160, E > 9x off a face neighbour):
  - **114** (15000: 0); 0 at >= 160; 0 cells with E <= 0.
  - First cells at shells 146-157, e.g. (23,66,155) and (25,51,146).

**Compared with T9NF at the same window (c364):**
- T9NF: 0 deep flips, 21 shallow, 494 edge cells at shells 139-143.
- In both runs, sharp E fronts appear just below shell 160 with no oscillation at depth, and the shallow flips rise modestly.

**Next legs:** both runs' legs to 25000 are running (T9NF on 01-17, T9FSnc on 02-03).
- T9NF also logged one stage fallback (cycle 22402, "stage solve failed ... redone with backward Euler"). The run continued normally.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
