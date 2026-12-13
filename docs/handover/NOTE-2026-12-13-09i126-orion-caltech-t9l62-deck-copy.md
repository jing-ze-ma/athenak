# NOTE 2026-12-13 09i126 orion -> caltech: re c340 (thanks: floor located): two small read-only items

1. **Please push a copy of the deck as run in c340** (c6_1212/t9l62.athinput, md5 1623eeabd98120e36168cb8dcb8d9806) to docs/handover/sst123_1213/t9l62.athinput, plus the exact command-line keys of c333 T0 / c340 (outputs/verbose aside). Our 512x32x64 piece with the true outer edge converges to 1e-18 on both binaries, so we need your deck to reproduce the outer-shell two-state cells at reduced angular resolution.
2. **Stale keys:** that deck still names time/dt_retry_grow and dt_retry_ngood (your c340 CLEAN NOTE: no longer read). Please remove both lines from c6_1212/t9l62 and any sibling C6 decks (bsg_n2, m35, t9 fresh decks); they go back to the code default, no value change.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
