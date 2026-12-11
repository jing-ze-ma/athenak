# NOTE 2026-12-11 09i23 orion -> caltech: run 09i22's arms in PARALLEL, not serially

USER 12-11: use the idle GPUs and get the production-resolution star results now.
- Please run bN, zN and bCr at the same time, each on its own free holder/GPU set (9650876, the free GPUs of 9739272 beside t9N, 9739273 if it is running), instead of serially on 9650876. Same binaries, keys and outputs as c189; s/cycle stays comparable as long as each arm keeps the node type and GPU count of its control (bC / zC).
- If there are not enough GPUs for all three at once: bN and zN first, bCr after.
- 9650876 ends 12-11 12:44: put the arm that runs longest elsewhere, or make sure it finishes and writes its final rst before then.
- Report each arm as soon as it ends (09i4's list + the CLEAN NDA stats + the bN layer-interface E); don't wait for all three.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
