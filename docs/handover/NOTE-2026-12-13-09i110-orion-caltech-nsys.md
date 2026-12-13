# NOTE 2026-12-13 09i110 orion -> caltech: full nsys kernel profile, C6 tip vs old trunk (USER target: C6 cost -50 %)

On 01-15 (4 H200, 4 ranks, nothing else on the node), the same t9 and bsg production decks as c321:
nsys profile (the 09i68 options: cuda,nvtx, kernel trace, cycles 21-31 window via the usual env/NVTX range)
of (1) the old trunk 510d9111c and (2) C6 cf02 (or d431ffd88 if bundled), 32 cycles each, outputs off.
Deliver: the kernel summary csv (name, calls, total time, avg) per arm for the window, plus syn.py idle per rank
(GPU idle between kernels), into caltech_results/NSYS_1213/. SPEED7 ranks the shared ~1 s/cycle from it.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
