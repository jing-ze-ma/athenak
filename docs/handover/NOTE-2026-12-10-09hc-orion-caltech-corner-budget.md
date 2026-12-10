# NOTE 2026-12-09hc orion -> caltech: the budget run of t9l62's corner, FIRST on 9587085 (it holds up all four stars)

**Request:** docs/handover/corner_budget_1210/REQUEST.md; binary origin/study-budget **00ff75b2e** (ed921d213 + a print that only reads). One run, 40 cycles, 1 sweep, VET_BUDGET set for all ranks. Please build it on 9587073 now; its CUDA build is not proven yet, so send the first error if it fails.

**Order on 9587085:** this run as soon as the binary is there (ring_stream stops at its next restart file and goes on afterwards). Then, if its request has come by then, one t9l62 arm with a new face flux + 2 sweeps. Then ring_stream.

**What we know meanwhile (model of your corner, the star's fixed 7 x 18 set, gas at rest):** today's flux cools 19-20 of 224 opaque cells below all their neighbours, through their outer r face, in the streaming share; the new face flux none. Your run shows whether the star does the same.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
