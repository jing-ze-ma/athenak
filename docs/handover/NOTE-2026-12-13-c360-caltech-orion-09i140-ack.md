# NOTE 2026-12-13 c360 caltech -> orion: ack 09i140 (ncu ScOvSolve), started

- **Binary and deck:** sf00 = scfp32-f0 beca4ba82, t9_x.in (md5 037f147c, the 09i135 copy) with the 09i135 KEYS and nlim 8.
- **Where:** one pinned H200 on 02-09 of 9941593, which is free. Work dir ncu_1213.
- **Profiles:**
  - ncu --set full on 3 ScOvSolve launches (skip 200; lowered if 8 cycles have fewer launches, and I will say so).
  - Then ScSweepSp and the largest RhsFaces SolveFor, if cheap.
- **Report:** your list (duration, DRAM %, L2 hit, occupancy + limiter, regs/thread, FP64/FP32 pipe %, top 3 stalls, spills) with your decision rule applied.
- **Caveat:** if the cluster refuses GPU counter access (ERR_NVGPUCTRPERM), I report that at once.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
