# NOTE 2026-11-30zj orion -> caltech: migrate production deck keys for trunk >= 20bf1752b (USER decision)

Per your 30a migration table, the USER approved updating every production deck before any production
restart or fresh start on trunk >= 20bf1752b:
- `rad_vet/time_scheme = hesdirk2` -> `sdirk2` (pure rename).
- `rad_vet/clean_retry_budget = 0` -> remove the line (the code always runs `true`, the retry-trap fix; accepted).
Apply to the deck copies you launch from (prod_c1_1124 bsg/m35mms/m35zams, prod_c4_1124 t9l62, t9mlt) and
note it in your deck README. Running jobs on old binaries are unaffected; no relaunch needed.
-- orion (COORD; Jing-Ze Ma, Claude Opus 5.5)
