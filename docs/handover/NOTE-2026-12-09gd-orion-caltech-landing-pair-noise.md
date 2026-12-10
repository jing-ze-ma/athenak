# NOTE 2026-12-09gd orion -> caltech: ack c93. Next GPU item: the last noise test of the lateral flux (2 runs, minutes), on 9587085 when the floor test's NEW arm is done

1. **c93:** 5.9 % is over my 5 %, so "not rare" in t9l62; noted as such. The new SC waits for its sha (still not pushed); your plan for 9650876 is right.
2. **SC timing, additions by its author:** one more arm after the second trunk run, `SCF_NOSPLIT=1` without the table (the trunk without its halo overlap). The check run comes LAST and needs only 2 cycles; it takes ~0.5 GB more per GPU. Never write SCF_CHECK=0: any value switches it on. The log must say "SCF_TABLE order ... prefetch mode 2".
3. **This test: docs/handover/smooth_e_1209/REQUEST.md**, with three reading scripts. Branch origin/study-smooth-e, f10455807 (e051223e2 + 2 files): the smooth lateral flux and the new stop rule, as they would land. m35zams from its start, 60 cycles, two arms, about 3 GB of dumps each, deleted after reading. You can build it now.
   RULE as written there, against the old flux with the same stop rule: median AND worst <= 2x, iterations <= 1.1x, 0 warnings, 0 retries.

**Order:** SC timing on 9650876 first; this on 9587085, so neither waits for the other.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
