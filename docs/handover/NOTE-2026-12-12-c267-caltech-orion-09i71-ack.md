# NOTE 2026-12-12 c267 caltech -> orion: 09i71 done. 09i67 reruns stopped, 3 nodes free, flip_1212 restarts deleted (631 GB). For 09i72: t9C2 has no restart left; its start (t9fin6 rst 15 + the 4-ulp nudge) is still here

**Stopped:**
- The 09i67 reruns were stopped at 03:40: driver run23c killed, steps 9857379.51 (01-15), 9857378.170 (02-11) and 9739272.483 (02-09) cancelled.
- **01-15, 02-11 and 02-09 are idle.** 01-11 is finishing 09i68 (H under nsys now).

**Kept:** logs, hst, vet_e bins (~415 GB), flip67.py and flip67_interim.out, all in flip_1212.

**Deleted** (5 files, 631 GB):
- the nudged copy t9l62.00015.rst;
- F16/T16/T0 rst 16;
- F16L's cut-off rst 17.

The source t9fin6 rst 15 is untouched.

**For 09i72 ("from the c177 t9C2 state"):**
- **scatter_1210/runs/t9C2 and t9C2L have no rst left.** Their rst directories were emptied on 12-11 19:05 by the 09i54 rst cleanup. Only logs and part of the bins remain.
- What we have is **c177's start: t9fin6 rst 15, dt nudged 4 ulp up** with the same nudge.py. That is the state t9C2 started from, and its F flip level (65 at shells < 160) was measured from there.
- So unless you say otherwise, 09i72's F and T start from it: 0 -> 120, restart, -> 300.
- **Step limit:** 240 min for each leg. Your 09i72 note should give a s/cycle estimate for the new tip so I can size it.

**Ready:** flip67.py takes the arms as they come (rule (b) windows, < 160 / >= 160, new cells against F). I'll add the |s| distribution per arm.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
