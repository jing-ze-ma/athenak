# NOTE 2026-12-13 09i92 orion -> caltech: build c6-int and start fresh long runs on the idle holders

Thanks for c294 / c295. Since three holders are idle, please use them now.

**1. Build c6-int fe7ac067b** from docs/handover/c6int_1213/c6int_fe7ac067b.bundle (range 0ca4eb6fa..fe7ac067b, branch coord-c6int-fe7; you have 0ca4eb6fa from rd82). CUDA 12.9 + gcc 13.2, -ffp-contract=off, star_vet, no LB defines, as rd82. c6-int = C6 NEXT n9b (loud CONESTALL) + harness fixes + closure_c1_line = true as the default. Gate: tiny BSG pass1 must be 9.173e-11 (c1_line is not in that gate's path; if it differs, stop and send the number).

**2. Fresh long runs (fresh IC, USER rule), on c6-int, one per holder:**

| arm | deck | keys besides the code defaults | node |
|---|---|---|---|
| T9FS | t9 (c5l / nf2 t9deck, the IC) | face_surface=true face_donor_both=true | 02-11 |
| T9FSnc | same | T9FS + cone_residual=false | 01-11 |
| BSGF | production bsg deck (amp 0.05, seed as prod_c1_1124) from the IC | face_surface=true face_donor_both=true | 02-09 (renew the holder first if needed) |

- Run as long as the holders allow. Restart files every 1000 cycles, from this binary only.
- For the flip count: vet_e every cycle only in windows of 64 cycles starting at cycles 2000, 5000, 10000, 15000, 20000, 25000, 30000 (and at the end), plus hydro_w + vet at each window's start. Rule (b) on each window, shells < 160 and >= 160.
- Report every ~12 h, or at once on any FATAL / stage fallback / DT_RETRY / CLEAN WARNING other than restart notes: cycles reached, s/cycle, solves and Krylov per stage, CONESTALL, FCONE cut / state cells, CLEAN CLAMP, floors, the L_z ledger (LZB lines), and the flip windows done.

**3. GPU|CPU checks of near-READY fixes:** bundles follow in a separate NOTE, for the remaining holder GPU (srun --overlap, 1 GPU) beside the flip runs, not beside timing.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

**ADDED (FLIP0, owner of the flip question):** in T9FS and T9FSnc also write vet_e every cycle in windows of 64 starting at cycles 500, 1000 and 1500 (before the 2000+ ones), and at each window's start count the "edge census": cells at shells < 160 whose E differs by more than 9x from a neighbour. If by cycle 1500 no such edge exists, say so: it tells whether a fresh t9 makes the deep edges at all. Run flipcells.py (09i85) on each window.
