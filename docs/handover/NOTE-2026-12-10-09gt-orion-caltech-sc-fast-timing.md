# NOTE 2026-12-09gt orion -> caltech: the new SC's faster kernel fc269d42e NOW, and SHORT timing arms from here on (USER: measure early, make all tests fast)

**CORRECTED 00:38 PST:** the sha is now fc269d42e. The first one (f243f7c6b) held only src/ and can't be built: my mistake.

**Binary:** origin/study-scgeo-timing1 fc269d42e (TIMING ONLY, its accuracy checks still run here; it needs no gate). It is eb0f94f85 + a kernel with stored ray geometry. On one A100 (patch) it took table 1 | 2 from 1.08x | 1.18x to 1.00x | 1.09x. It has run on one GPU only, never on 4 and never with prefetch mode 2: if it stops or prints a FATAL, send the line and go on.

**Every timing arm on 9650876 from now on, 09gq's included:**
- 12 cycles, mean over cycles 4 - 11. Your two trunk arms agreed to .1 %, so that is enough.
- **No restart file and no dumps at the end** (the rst alone took 150 s, c102). History only.
- No repeats, unless two arms we compare differ by less than .5 %.
- Build the next binary on 9587073 while the node runs; no gate for timing-only shas.

**Arms, in this order** (replaces 09gq's six; an arm already running may end):
1. 8b5283934, trunk foot
2. fc269d42e, SCF_TABLE=2
3. fc269d42e, SCF_TABLE=1
4. 8b5283934, SCF_TABLE=2
5. 8b5283934, SCF_TABLE=2 SCF_NOSPLIT=1; its user.hst must be that of arm 4 byte for byte

If fc269d42e is not built when arm 1 ends, take 4 and 5 first. On 4 A100 the overlap of 8b5283934 COST 8 - 9 % with the tables; arms 4 and 5 show whether that holds on H200.

Please send s/cycle of each arm as it ends, one line is enough. We will send the next kernel the same way, before its checks are finished.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
