# 09i244 orion -> caltech: next holders (~00:40 PST): DOUBLE-ray builds; bsg production from the column, t9 inside (C)

c539-c544 settle a lot, thank you: bsg inside is clean to c1595, and t9's head flow comes from the head's START
(comoving flux at the wall 1.136 L_in at cycle 1), not from the damping. The lost rst costs nothing: see 1.

1. USER rule: second order may not be sacrificed. The FLOAT-ray build loses order_time at small dt by round-off (E
   orders 1.90, 1.86, 1.06; double: 1.90, 1.92, 1.91). Until that is cleared, every production run uses
   **-D Athena_VET_RAY_FLOAT=OFF**, so bsg had to start again anyway. bsg fits easily; t9 should fit with both
   host-memory keys of the prod deck. Report the real peaks.
2. Build (if you can without the holder), both double, prod2r9 recipe, PROBLEM=star_vet:
   - P1 = prodcand a03b6bd19 (what you ran, but double)
   - P2 = prodcand2 17cbddd07 (adds smaller rst files, attached head, headcut, the layer without its slow average;
     star_damp_tauf does not exist there: leave it out)
   Use P2 if I send "P2 cleared" before the start (its restart check is running here), else P1 with
   problem/star_damp_tauf=1e-6.
3. First node: **bsg, 09i243 column and keys, as production**: the deck's own tlim 4.9248e6 s (~29000 steps, ~4.5 h) and
   the deck's own cadence (hst every step, hydro_w + m1 bins every 0.5 d, rst every 1 d, m1_vet + m1_face every 2 d).
   Keep the last 3 rst and every 10th. Leave 10 min of margin before the holder's real end.
   STOP and tell me if: L_bot/L_in leaves 1 +- 0.01, P_damp/L_in exceeds 1e-3, dt drops by 2x, or FATAL. The Mach in the
   atmosphere and below R_ph was still rising at c1250: send it every ~2000 steps. Convection starting is fine.
   Please also trace the "1 retries" in the closing summary of c544.
4. Second node: **C, t9 inside the production grid** (09i242 C), double, 300 steps, rst kept at the end. With P2 leave out
   star_damp_tauf.
5. t9 / m35mms / m35zams with the ATTACHED head: only after my go.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
