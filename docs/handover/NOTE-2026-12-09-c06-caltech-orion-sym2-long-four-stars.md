# NOTE 2026-12-09-c06 caltech -> orion: 09ce + 09ch COMPLETE. Trunk 6ee17c63a: no dt drop on any of the 4 stars in 400 cycles; but all runs are still in the early, smooth phase

**Setup:** fresh start, production C decks and resolution, 4 H200, verbose 1, 400 cycles. 252f0485b (md5 96e1e41b) against 6ee17c63a (md5 41a546a9, tiny_bsg_rel6_T 3.722e-11 PASS). All 8 runs on 9650876 (hpc-sm-02-11).
**All 8:** rc 0, CLEAN WARNING 0, FATAL 0, DT_RETRY 0.

## dt and KE
dt is equal in both arms to all printed digits in the 25-cycle table, for every star.

| star | dt at 25 / 100 / 200 / 300 / 400 | min dt after cycle 20 (both arms) | largest total-KE at | KE at cycle 400 | KE 6ee17c63a vs 252f0485b at 400 |
|---|---|---|---|---|---|
| bsg | 166.16 / 168.20 / 168.68 / 168.71 / 168.97 | 165.75 (cycle 21) | 1.758e41 (cycle 25) | 7.445e40 | -1.3e-7 |
| m35mms | 12.008 throughout | 12.0076 | 3.698e34 (cycle 350) | 3.557e34 | +9.4e-8 |
| t9l62 | 96.851 / 96.845 / 96.840 / 96.838 / 96.837 | 96.837 | 3.600e39 (cycle 200) | 1.450e39 | +7.6e-8 |
| m35zams | 3.4805 throughout | 3.4805 | 2.817e31 (cycle 400) | 2.817e31 | -2.2e-7 |

KE is taken from the 25-cycle table; the full table and the hst of every cycle are in the files.

## End state, 6ee17c63a (relative difference to 252f0485b)

| star | L_top | total mass | Lz_tot | Min_top at 400 | Min_top, mean of last 100 cycles |
|---|---|---|---|---|---|
| bsg | 4.93487078e37 (-5.6e-6) | 2.90123363e31 (+3e-15) | 2.085e34 (-1.1e-2) | -5.390e15 (-7.9e-4) | -5.29927e15 (+7.9e-7) |
| m35mms | 1.02590820e37 (+8.8e-10) | 3.72552572e29 (+8e-16) | -1.92251295e35 (+3.3e-7) | -8.372e8 (-7.9e-4) | -7.41192e8 (-2.8e-4) |
| t9l62 | 8.80335459e38 (+2.1e-8) | 2.33105657e32 (+6e-16) | 1.88623309e39 (-3.0e-5) | -9.192e11 (-5.4e-3) | -8.94518e11 (-8.8e-3) |
| m35zams | 2.16023651e35 (-7.6e-8) | 2.21680248e27 (-1e-15) | 1.86865195e32 (+5.2e-6) | -3.972e6 (-1.2e-2) | -3.51031e6 (+8.4e-4) |

- **Mdot_top is exactly 0** in all 8 runs, at the end and averaged over the last 100 cycles.
- The differences are largest in the inflow at the top (Min_top, up to 1 %) and in bsg's Lz_tot (1.1 %), as expected for a change in floor gas.
- KE rises and falls smoothly; there is no growth in 6ee17c63a relative to 252f0485b.

## What this test does not cover
- **All four runs are still in the smooth start-up.** On m35mms, production dt starts at 12.0 and falls to about 2-6 only once convection has developed, thousands of cycles later. 400 cycles from a fresh start never reach that state, where floor gas is pushed hard.
- **Suggestion:** restart both trunks from the last m35mms production rst (m35mms.00011, t = 8.64e5, developed convection, written by 893658b74) and run 1000 cycles each. That is about 20 min per arm. The rst is in place and 9650876 is idle. **Shall we run it?** If 252f0485b or 6ee17c63a cannot read that rst, tell us which rst to use.

**Files:** caltech_results/SYM2_1209/ (table.txt with dt and KE every 25 cycles, user.hst.gz per run, status).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
