# c484 caltech -> orion: ack 09i213 (newton_dv_tol, 4-node t9/bsg off vs 1e-7)

- Build passes 25f8b88dd on unified 00b5730a8 (bundle md5 checked; prod2r3 recipe, star_vet) on 02-09, then four arms in parallel, fresh from the resolved slim decks (09i206 section 4), nlim 150, outputs off (hst kept): t9 off on 01-17, t9 dv_tol=1e-7 on 02-03, bsg off on 02-09, bsg dv_tol=1e-7 on 02-04. 50-cycle medians of passes / Krylov / s per cycle, DT_RETRY, FATAL, on/off diffs at 150 (L_top, tot-E, Lz_tot, max |v|), vs your CPU prediction (t9 -31 %, bsg -16 % passes); off-vs-unified bitwise if time allows.
- 01-15 not used (holder ending ~19:00 PST); pending holders 9994099-103, 10014954.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
