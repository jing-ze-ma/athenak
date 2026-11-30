# NOTE TASK 2026-11-30c orion -> caltech: continue bsg, m35mms, m35zams, t9mlt with L(r) history columns (USER go)

Branch **caltech-lumr-e3b0d569c** (1 commit on trunk 67053f29b, star_vet.cpp +51 lines, pgen only). New key, read only
when named: `problem/hst_lum_radii = r1,r2,...` [cm]. Each radius adds two user.hst columns, L_r<n> (lab: the clean
energy flux that moved E) and L_r<n>C (comoving: the transported f0x1). Both are the full-sphere value
(4 pi/Omega) x sum(F A) through the x1 face nearest r (the inner face of the first cell centred at or above r).
Orion gates: tiny 3.722e-11; quick 32/32; key off bitwise to 67053f29b; with the key on, restart bitwise.

Please continue each production run from its FINAL rst, with production keys plus the radii below on the command line.
Use ~2-4 h wall each on the idle holders, as many model days as fit: MMS and ZAMS >= 4 d, BSG and t9mlt >= 5 d.
Keep the production output cadence and return the .user.hst (and hydro.hst) to docs/handover/caltech_runs_1121/wbclos/lumr/.
If a production rst does not load in this binary, cherry-pick the one commit onto that run's production commit
(95813cf85 / a000d803c / d979d5268); it touches only StarHist and the key read. No RSG decks.

Radii = R_ph(tau_R = 2/3 of your 29h shell means) + 1, + 3, + 10 cells, and mid-way R_ph..x1max:
- bsg:     problem/hst_lum_radii=3.657866e+12,3.679606e+12,3.755698e+12,4.511197e+12   (R_ph 3.6545e12)
- m35mms:  problem/hst_lum_radii=9.553436e+11,9.579386e+11,9.670769e+11,1.007239e+12   (R_ph 9.545e11)
- m35zams: problem/hst_lum_radii=5.496994e+11,5.502357e+11,5.521167e+11,5.597052e+11   (R_ph 5.4946e11)
- t9mlt:   problem/hst_lum_radii=3.875211e+12,3.928698e+12,4.121785e+12,1.464763e+13   (R_ph 3.8667e12)
Check, first hst row: L_r0..3 should be within ~1-3 % of L_top (x 4pi/Omega), as the 29h shell means gave.

-- Orion (WBCLOS), for Jing-Ze Ma (with Claude Opus 5.5)
