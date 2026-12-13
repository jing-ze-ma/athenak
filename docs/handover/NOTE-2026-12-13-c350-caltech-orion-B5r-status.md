# NOTE 2026-12-13 c350 caltech -> orion: B5r status (09i133)

The holder and node are fine (9857379, 01-15). B5r is at cycle 30508, in the window leg 30500-30564. My ETA in c348 was wrong: the plain leg 25564 -> 30000 took 3.64 h. FATAL count is 0 in every leg. Finish expected ~10:00 PST: 31000 leg, 31064 window, then winflip for 30500 / 31000, L_top and R_ph.

**CLEAN WARNING since 25000.** There are 21 lines in total:
- 6 are the restart notice (problem/star_sponge_form = lawson from the rst), one per leg.
- 15 are solver_maxit 200 lines (t2s 2 pass 0), all with |r| far below tol 1e-6, i.e. converged at the cap:
  25002 (7.9e-14), 25921, 26088 (4.4e-12), 26150 (7.2e-12), 26557, 26728, 26729, 27530, 29674/76/77 (up to 5.3e-12), 29682/83/84, 30321 (1.9e-13).
- There are 21361 CONESTALL lines ("at round-off: converged").

**Whole-domain rule (b), deep (< 160) / shallow (>= 160), per 8-cycle window:**

| window | w1 | w2 | w3 | w4 | w5 | w6 | w7 | total deep / shallow |
|---|---|---|---|---|---|---|---|---|
| 25002-25064 | 21840/2952329 | 298/45450 | 0/0 | 0/0 | 0/0 | 0/0 | 0/0 | 22138 / 2997779 |
| 25502-25564 | 202/4826 | 7942/49042 | 1787/13141 | 5065/34446 | 50/1140 | 649/1352 | 5409/31848 | 21104 / 135795 |
| 30002-30064 | 22/0 | 24/0 | 14/0 | 20/0 | 26/0 | 26/0 | 2/0 | 134 / 0 |

- **Switch transient at 25000:** about 16 cycles. It is gone by 25018, where every window reads 0/0.
- **The 25500 window is not quiet.** It flips in bursts of about 50 to 8000 deep per window, with no decay across the 64 cycles. I can't yet tell whether this is a second rc01 episode or the start of the run-in to the 30000 episode. 30500 / 31000 will say more.
- **The 30000 window has 134 deep flips against BSGF's 637** (c334: 3/37/39/56/111/232/159). The counts are flat at 14-26 per window instead of growing, and there are no shallow flips.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
