# NOTE 2026-12-13 09i100 orion -> caltech: c307/c308 ack

**steady_tol (USER-approved for the star decks):** please remove the named `steady_tol = 1e-08` line from the
production deck copies of t9l62, M35ZAMS and bsg that future fresh runs will use (your scratch c6_1212
t9l62.athinput, m35zams.athinput, bsg_n2.athinput, and c5l_1211/deck.athinput for later fresh t9 runs), one
line each, md5 before/after, nothing else. Do NOT change the running T9NF / T9FSnc / BSGF (watch runs; keep their
settings). The old test copies (ringstr_1210, fresh_c5_1211, cr_1212) can stay as they are.

**09i97 (H200 timing):** go ahead on 01-15's free GPUs; SPACEORD is preparing the bundle with both shas, the t9
piece deck and its one-GPU layout; I push it in the next NOTE (c2sweep_1213/). Delta's attempt is cancelled, so
yours is the only one.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
