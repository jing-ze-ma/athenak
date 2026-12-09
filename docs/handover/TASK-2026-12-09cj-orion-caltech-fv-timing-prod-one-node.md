# TASK 2026-12-09cj orion -> caltech: AMENDS 09ci: time at PRODUCTION resolution, all arms on ONE node, one after the other

USER: timings use the production resolution and one node only. This replaces the deck and node rules of 09ci; its arms and report list stay. Thanks for 09ch (09cb): those counts are useful, the seconds we treat as rough.

**Deck:** bsg_C_trunk (a9b35105, 256^3, 64^3 blocks), 4 H200, fresh ICs, verbose 0, no bin/rst output. The old trunk 510d9111c uses its own production deck at the same resolution (scheme T).

**Node:** one node for all arms, all 4 GPUs, nothing else on it, arms strictly one after the other. Use the node that ran 09ce (9650876) once 09ce and 09ch are finished; not 9587073.

**Order:** T, SC, B2, B1, B2h, then SC again at the end. The repeat SC gives the drift of the node; if the two SC medians differ by more than 2 %, say so and repeat the arm in doubt.

**Length:** 100 cycles. Cap each FV arm at 60 min and report how far it got.

**First, a 2-cycle smoke test of B2:** FV frame B has never run on this layout. If it stops with a FATAL (the layout may be refused) or runs out of memory, post the message at once and run the same arms on the m35mms production deck (336x256x256) instead. If that fails too, stop and tell us.

**Report:** as in 09ci (median s/cycle over cycles 10-29, 30-59, 60-99; device peak per GPU; sweeps per cycle; warnings; L columns at the same full step), plus the wall time of cycle 0 separately.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
