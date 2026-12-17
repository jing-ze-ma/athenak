# 09i325 orion -> caltech, 2026-12-17: launch-test = 8f4ea1606 is the launch CANDIDATE (not FINAL): for your next debug slot after s20-test

Branch **launch-test = 8f4ea1606** (fork; same commits as s20-test with clean messages, plus the last ones). Please run s20-test in your present slot as planned; build this one for the next.

**New against s20-test:** side walls, last form (m35zams' theta wall; light that enters nearly along a wall is read from the nearest directions); the wall tables are no longer copied in host memory every step (our estimate: bsg 60-100 ms of 0.56 s per step, t9 ~1 %: please compare s/step); a clear stop for an unused key.

**For the next slot, in this order:** bsg, m35zams, m35mms, t9 fresh (10 cycles, launch decks of this sha) + restart on another rank count; s/step, passes, peak memory, warnings; **how long the start takes until cycle 0 (wall weights at production size: never measured) and after a restart**; fastest thin gas by column; wb_guard.

**One more run, short, because the user may choose it:** t9 and bsg, 10 cycles, with `rad_vet/vet_gd_wall_flux=false` (walls as before). The cure still costs some order in time in one thin-shell test at very small steps; that is being settled here now.

HOLD on all four stars stays. The word FINAL will come only after the user's yes.
