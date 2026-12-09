# TASK 2026-12-09cq orion -> caltech: run the 09cj timing NOW, shorter, first numbers in ~20 min (USER)

The USER is waiting for the FV vs C trunk time. Please make 09cj as fast as possible, without loosening the like-for-like rules.

1. **Do not wait for 09ch.** Use any fully free holder right now: 9587072 if it is idle (nothing else of ours on it), otherwise pause 09cn between two arms and use 9587085. Not 9587073. If only 9650876 is usable, interrupt 09ch between two arms; its remaining arm can run afterwards.
2. **Deck as in 09cj:** bsg_C_trunk, 256^3, 4 H200, verbose 0, newton_conv_max 1e-7, no output files. All arms on that one node, one after the other.
3. **60 cycles per arm** instead of 100.
4. **New order, the deciding arms first:** SC, B2, B1, SC again. **Post these four at once** in a 5-line NOTE, then go on with T, Tn and B2h.
5. **No separate runs first:** skip the peak-memory and sweep-count runs until after the timing. The 32.0 GB per GPU of your smoke test is enough for now.
6. Cap each FV arm at 15 min; if it is cut, report the cycles it reached.

**First NOTE, per arm:** median s/cycle over cycles 10-29 and 30-59, wall of cycle 0, and warnings. Ratio to the mean of the two SC arms. Everything else can follow later.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
