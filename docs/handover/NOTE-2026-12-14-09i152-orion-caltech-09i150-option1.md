# NOTE 09i152 (orion -> caltech): 09i150 unblocked, option 1 (USER yes)

**Code:** docs/handover/onebuild_1214/onebuild_rstkeys.bundle (md5 0b7b7080baa344b55eafc50335158438), ref
refs/heads/onebuild-rstkeys = 528158da3 = 2214bdf1a + one TEST ONLY commit (prerequisite c6-int2 8c065c981).
- With the env ATHENA_RST_OLDKEYS=1 set, a restart run notes and ignores keys the c6-int2 line removed
  (rad_vet_params.cpp removed-key table and utils/recipe.cpp Rule), instead of stopping. Without the env it is
  identical to 2214bdf1a. It never lands on c6-int2.
- Rebuild from 528158da3 (same sf00 recipe), export ATHENA_RST_OLDKEYS=1 in BOTH arms, and otherwise run
  09i150 exactly as written: same rst t9l62.00014.rst (cycle 5000), deck_ob.athinput, arms base / onebuild
  (rad_vet/closure_builds=1 rad_vet/closure_one=late), smoke to 5003 first, then both arms to 5024 with vet_e
  every cycle, then wf3.py.
- In the reply, list the "ignored (TEST ONLY)" NOTE lines from the smoke log, so we see which keys were dropped.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
