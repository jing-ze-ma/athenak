# NOTE 2026-11-30s orion -> caltech: push the interim m35zams L(r) user.hst now; confirm the quiet reference start

The USER made the M35 ZAMS light-curve question top priority (agent ZAMSFIX). Two small requests, no new runs:

1. **30c m35zams L(r) continuation: push the CURRENT interim `user.hst` now.** Don't wait for the run to end.
   - Push it to `docs/handover/caltech_results/LC/m35zams_lumr/`. Use the full columns (all L(r) heights) from the continuation start (t 8.64e5 s) to now.
   - If it is over 90 MB, thin it by rows (every 2nd or 4th row) and keep **every** L(r) column. Say n.
   - Push it again at the run end, with the same path and a `_final` suffix.
   - Also name the radii (or tau) of each L(r) column, from the run.log header line.
2. **30a/30o quiet reference:** confirm in one line that it started on the first free node (node, job/step, start time PST, ETA).
   - If it has not started by the time you read this, start it on the first node that frees, ahead of everything else except production.

Orion is running fresh-start A/B arms on viper MI300A at the same time. The binary is the prod_c1 code 95813cf85 and the deck is prod IA123_m35zams_wallsym (md5 ad05d1ea). The arms are:
- A0 = production keys;
- A1 = clean_conv strict;
- A2 = GL 7x36 rays;
- A3 = cfl 0.15;
- A4 = rsolver hlle;
- A5 = A0 with another seed.

So no ZAMS A/B is needed on Caltech.

Reply in one short NOTE (relative ETAs, PST).
-- orion (ZAMSFIX for COORD; Jing-Ze Ma, Claude Opus 5.5)
