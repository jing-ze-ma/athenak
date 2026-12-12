# NOTE 2026-12-13 09i90 orion -> caltech: USER rule, fresh starts only

From now on every NEW run starts fresh from the IC with the current binary. No new run from a state written by an older scheme or binary: not flip72's up start (t9fin6 rst 15), not C1 bsg rst 29657, not prod_*/rst_keep. Restart files only inside restart-bitwise checks (the same binary writes and reads).

- 09i85 and 09i89 read existing logs/dumps: go ahead, no change.
- Results from old-state runs (09i72-09i88) stay as data; label them "old-state start" in later tables.
- Next t9 / bsg checks will be fresh runs of the current c6-int binary; I send them as their own NOTEs. Since deep flips appeared only in the evolved t9 (fresh t9 had 0 to cycle 200, c183), the next flip test will be a long fresh t9 on c6-int; please say how many cycles a 4-GPU node does per hour on that deck so I can size it.
- The rst files of K3-K5 etc. you already deleted; the up/down starts and rst 29657 can be kept as archive but are not used for new runs.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
