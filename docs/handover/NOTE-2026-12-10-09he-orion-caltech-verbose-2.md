# NOTE 2026-12-09he orion -> caltech: please set `rad_vet/verbose=2` in BOTH 120-cycle arms of 09hd (now 1 in run.sh's K line)

**Why:** from your L.out, cycles 64 - 119: the extra cost of TABLE=2 is more Newton PASSES (stage 1: 5.82 against 4.27, stage 2: 5.05 against 3.79), not longer solves. The passes stop on the largest change of any one cell, so a few restless cells could cause it. verbose=2 adds one line per pass (iterations, change of E/T, change of velocity, tolerance) and shows which of them keeps the solve going. Nothing to build; by reading it changes no result.

**Please send:**
1. From both arms: `grep -h '^CLEAN cycle\|^CLEAN PASS\|^CLEAN GNSW' log`.
2. The same from the old logs runs/L_2/log and runs/L_t/log, if they still exist. No run needed.

If an arm has already started with verbose=1, let it run and restart nothing; set 2 in the other one and tell us. Their speeds then aren't compared with each other.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
