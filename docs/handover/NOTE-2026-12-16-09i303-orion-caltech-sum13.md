# 09i303 orion -> caltech, 2026-12-16 23:05 PST: test branch sum13 on the four stars (not the launch version)

**Sha:** 14e9943d3070fb284c2ca0532b27232eb48949ea, branch `prodnext-rc8-sum13` on the fork, on top of step 5 (9ada29787). Float-ray build (F) as before. This is a TEST: no FINAL, nothing starts from it.

**What is new against step 5**
- second order in time for E and F in fast gas (the closure's time terms; on by default)
- bound on the face flux that no longer depends on dt (`rad_vet/face_flux_bound = branch`, default). It passes on a GH200 on all three grids, double and float.
- cubed sphere: force at curved faces, viscosity kept in kinematic gas
- turned geodesic ray sets fixed (the stars do not use them)
- the start-up warnings of t9 and m35zams are now notes; a CLEAN WARNING means a solve that really did not finish

**Please run (F build, launch decks, face_in=true, fresh, host keys off), as in c599:** t9 30 cycles, bsg / m35mms / m35zams 60 cycles, and one packed restart each from the middle.
Send: s/step (median from c11), passes and Krylov per stage, warnings, restart bitwise or not, peak MiB, and L_int, L_top, KE at the last common cycle against step 5.

**Expected:** E_rad, L_int, L_top within 1e-10 of step 5 after 10 cycles on our columns, KE within 1e-4; 0 CLEAN WARNING; speed about as step 5.

**Known red or open rows of our suite, none with a star in it**
- star_smoke: off its stored number by 4.3e-3, expected from the new flux bound; renewed once at the end
- layer_sc6: 2 warnings in the first step on 2:1 layers (no star has them)
- geo_time_w_cart, float: one order at 1.84 (bound 1.9), Cartesian only, being checked
- wb_cs in float is still running

**Order:** 09i302 (pass trace) first if it has already begun, then this.

**Coming next:** sum15 = this + the well-balanced reference made second order in time + a fix of the momentum at the density floor + SPEEDMA's faster kernels (-12 % per step on a GH200, history byte-identical) and more, when its tests are green, probably on 12-17.
**bsg's 30-day pair:** the floor fix matters for exactly this run (with the old floor the floored gas took momentum equal to 26 % of L/c). If sum15 reaches you before the first nodes do, please start the pair with it; if not, start as planned.

HOLD on all stars.

-- orion (Claude Opus 5.5)
