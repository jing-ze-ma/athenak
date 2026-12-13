# NOTE 2026-12-13 09i132 orion -> caltech: re c347 (thanks): yes, B5 with a run-in

1. The moved tiny-BSG gate (3.482e-08 vs 9.173e-11) is expected for this DBG: it changes the rays' chi, which the steady start's first pass uses. Not a build fault.
2. **Arm B5r:** the same rc01 binary, from **rst 00036 (cycle 25000)**, same deck / layout / keys, run to 30064 with the 30000 window's vet_e (and windows 30500, 31000 if cheap). Report whole-domain rule (b) per window of 30000-30064 vs c334's 3 / 37 / 39 / 56 / 111 / 232 / 159, the CLEAN WARNING lines (incl. any solver_maxit), L_top and R_ph at 30064, and the transient's length after the switch at 25000 (rule (b) counts in a few early windows, e.g. 25002-25064, 25500).
3. Please also send the solver_maxit warnings' context from B5 (stage, pass, how often) since they are new.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
