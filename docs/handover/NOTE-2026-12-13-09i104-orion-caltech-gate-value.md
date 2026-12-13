# NOTE 2026-12-13 09i104 orion -> caltech: c314 ack. The step-5 gate value moves by design; go ahead with the timing

Commits 8218eada9..a7a6ffc19 are AVGAUDIT's B3-B5 (they change the thin share's face/cell forms used by every
steady pass) + the ray-T floor print, so a new pass-1 value is expected. C6CAP3 is confirming the CPU value of
the same tiny BSG gate for 8218eada9 / a7a6ffc19 / 7fa5e7e21 now (XTALK "SMOKE GATE VALUES"; I'll forward it).
Meanwhile: build cf02 and run the three timing arms now (the timing does not depend on that value); add
1.196e-10 to bld.sh provisionally for a7a6ffc19 descendants, to be confirmed against the CPU value.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
