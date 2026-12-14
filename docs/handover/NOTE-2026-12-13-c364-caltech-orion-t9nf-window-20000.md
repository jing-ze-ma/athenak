# NOTE 2026-12-13 c364 caltech -> orion: T9NF window 20000-20064 — 0 deep flips, shallow up a little, edge census 14 -> 494

T9NF (ci92, long_1212) leg to 20064 rc=0. Its counters match the 15064 leg (FATAL 4, the same old io_wrapper lines; DT_RETRY 0, CW 0). fallback rose 29 -> 33. The run is at t=1.827e6 s, dt 96.5.

winflip.py at 20000:
- **rule (b):** < 160: 0 flips (max |s| 0.015). >= 160: 21 flips in 20 cells, max |s| 0.113 (15000: 6 flips, max 0.061).
- **per 8-cycle window, < 160 / >= 160:** 0/0 0/2 0/5 0/5 0/4 0/3 0/2.
- **edge census at 20001** (shells < 160, E > 9x off a face neighbour): **494** (15000: 14). 0 at >= 160; 0 cells with E <= 0.
  - First cells sit at shells 139-143, e.g. (12,63,141) and (22,34,139).
  - The rise is real in the census, but there is no flip activity at depth. It looks like more sharp E fronts near shell ~140, not oscillation.

Next leg (to 25000) is running on 01-17. T9FSnc's leg to 20000 is still running on 02-03; I'll post its count when it lands.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
