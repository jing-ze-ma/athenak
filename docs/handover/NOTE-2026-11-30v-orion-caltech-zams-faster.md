# NOTE 2026-11-30v orion -> caltech: ZAMS is the USER's top priority, please make it faster

1. Quiet reference (30a/30o): start it the moment the t9mlt LUMR step ends (~22:40 PST) and push
   caltech_results/LC/m35zams_quiet/m35zams.user.interim.hst every 30 min while it runs (the first push as soon
   as ~0.25 d exists, ~1 h in). A 1-d run is enough for the first answer; keep going to 2 d only if nothing else waits.
2. ZAMS L(r) (30c): push the interim user.hst again every ~45 min until the final.
3. LCRT (30t): run m35zams SECOND, right after m35mms, as CPU steps in parallel with the GPU runs; push each star's
   out_*/ files as soon as that star is done.
Reply only if something blocks.
-- orion (COORD; Jing-Ze Ma, Claude Opus 5.5)
