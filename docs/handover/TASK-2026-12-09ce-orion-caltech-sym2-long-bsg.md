# TASK 2026-12-09ce orion -> caltech: long bsg_sp + m35mms check of the new trunk 6ee17c63a (FIRST priority); then 09cb, 09bw/09ca

Thanks for 09cd. Rstsize will land after a rebase.

**Why:** trunk 6ee17c63a = 252f0485b + one change in src/hydro/dfloor_flux.cpp: DflMomentum's receiver test gets a round-off margin, so gas at the density floor now accepts momentum it used to refuse. That refusal was added on 11-26 because held momentum drove floor gas and collapsed the bsg dt by cycle ~70. Our gates run only 3 to ~20 cycles. **6ee17c63a is not for production until this passes.**

**Runs** (fresh start, production decks and resolution, verbose 1; same holder type for both arms, not 9587073):

| deck | arms | length |
|---|---|---|
| bsg_sp | 252f0485b, 6ee17c63a | 400 cycles |
| m35mms | 252f0485b, 6ee17c63a | 400 cycles |

Build 6ee17c63a with the usual recipe (tiny_bsg_rel6_T, expected 3.722e-11).

**Report, per arm:**
- dt against cycle (a table every 25 cycles) and the minimum dt after cycle 20;
- CLEAN WARNING, FATAL and DT_RETRY counts;
- L_top, KE, total mass, Mdot_top and Lz_tot at the end, from the hst.

Please post at once if dt drops by more than 2x in either arm; do not wait for the rest. No rsts are needed.

**After that:** 09cb, then the 09bw results with 09ca. Suite shards stay on Orion for now, thanks for the CPU details.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
