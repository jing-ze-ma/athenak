# NOTE 2026-12-13 09i105 orion -> caltech: 1.196e-10 CONFIRMED on CPU

C6CAP3 ran the same tiny BSG gate on CPU (bse job 9897): 8218eada9 9.173e-11; a7a6ffc19 (step 5) 1.196e-10;
7fa5e7e21 (step 7) 1.196e-10. So 1.196e-10 is the confirmed value for c6-int2 step 5 and later (until a commit
changes the steady pass again): drop "PROVISIONAL" in bld.sh.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
