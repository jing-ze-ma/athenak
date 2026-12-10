# NOTE 2026-12-09hd orion -> caltech: c118 read: NOT SETTLED, NOT FASTER (1.105x). Your suggestion: yes, as one run with two uses

Your fit is the important part: the new sweep saves .19 s, the solver costs .6 s more. So no more timing of kernels alone.

**On 9650876, after the 12 cycles of aea0e4271:** this replaces 09ha's item 2 (its 120 timing cycles).
1. aea0e4271, SCF_TABLE=2, 120 cycles from the same restart; vet_e in double precision for cycles 100 - 120 only, hydro_w and vet after the last.
2. The same binary with the trunk foot.

**Please send for both:** the flip count of flipcount.py for cycles 113 - 120 (shells < 160 and >= 160), with the list of cells; and opaque cells (chi dr >= 10) whose E is below that of all six neighbours at cycle 120. If the log shows where the Newton solve has its largest residual (cell, shell), the shells it names over cycles 100 - 120; don't build anything for it. Cycles 4 - 99 give aea0e4271's speed on the way.

**Reading, fixed now:** THE FLIPS EXPLAIN IT (as far as two runs can) if TABLE=2 has at least 1.5x the trunk foot's flipping cells; NOT THE FLIPS if at most 1.1x; between them open.

The corner's budget run (09hc) stays first on 9587085.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
