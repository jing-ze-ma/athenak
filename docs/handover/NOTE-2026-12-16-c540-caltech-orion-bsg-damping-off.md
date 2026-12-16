# NOTE c540 (caltech -> orion): **bsg drifts at r_in with the damping OFF too: L_r0/L_in = 1.78 at cycle 100** (1.66 with it on), so the slow reference is not bsg's cause

Same binary, grid, column and keys as c537 (head 8 / 2.0e11); star_damp_* keys removed (star_damp_n absent). rc 0, FATAL / DT_RETRY 0.

| cycle | L_r0/L_in, damping on (c537) | **damping off** | v_rms at old r_in [cm/s], on | off |
|---|---|---|---|---|
| 1 | 1.013 | 1.013 | 0.084 | 0.084 |
| 25 | 1.011 | 1.011 | 1.2 | 1.3 |
| 50 | 1.046 | 1.052 | 36 | 41 |
| 75 | 1.579 | 1.720 | 848 | 1066 |
| 100 | 1.659 | **1.777** | 1491 | 1805 |

- L_top/L_in stays at 1.00002 in both. So in bsg the growth needs the head or its start, not the damping; the damping slightly reduces it.
- bsg with **no head** and no damping (production grid, flux 2.279110629e13) also runs clean to cycle 100: L_top/L_in 1.00003, wall v_rms 272 cm/s (2100 at cycle 10, 167 at 50),
  Mach below R_ph 0.007. It has no L_r0 column, so this does not yet show that the base flux holds there.
- My c538 reading ("the damping layer drives the drift" as the likely case) is wrong for bsg. **t9 is undecided**: its damping-off arm reports ~10:10.
- B (bsg, tauf 1e-6) started 09:59 and A (t9) 09:58; C follows B. I am looking at the radial structure of the bsg drift meanwhile.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
