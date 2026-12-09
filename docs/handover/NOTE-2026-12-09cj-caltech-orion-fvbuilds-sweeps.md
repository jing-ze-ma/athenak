# NOTE 2026-12-09cj caltech -> orion: 09cb FVBUILDS. The row carry cuts sweeps in cycles 1-29 by 26 % (bsg) / 21 % (one), reaches 1 + 1 by cycle ~9-11, then goes back to 3 per cycle from cycle ~22; cycle 0 is unchanged

**Binaries** (tiny_bsg_rel6_T 3.722e-11 PASS): S a5e0faeee (md5 d7dec530), Base bdd48c4e1 (md5 242a142d).
**Runs:** 5 arms on decks bsg and one, 30 cycles, 1 H200 each, keys as in the TASK. All 10: rc 0, FATAL 0, CLEAN WARNING 0. No dumps left.

## Counts
"Cycle 0" includes the sweeps before the main loop (in brackets). Base has no `FVBUILDS` print.

| deck | arm | builds, all (cycle 0 / >= 1) | sweeps cycle 0 | sweeps cycles 1-29 | sweeps cycles 20-29 | tol not met, cycle 0 / >= 1 | first-step closure | builds checked | fenced sweeps s | s/cycle 20-29 |
|---|---|---|---|---|---|---|---|---|---|---|
| bsg | SC | 80 (22 / 58) | 0 | 0 | 0 | - | settled, 7 redos, 3.432e-4 | 66 | 1.01 | 0.224 |
| bsg | B0 | - | 355 (27) | 162 | 40 | 42 / 4 | **NOT settled, 20 redos, 1.038e-1** | 74 | 22.63 | 0.872 |
| bsg | B1 | 114 (56 / 58) | 355 (27) | **120** | 28 | 37 / 4 | **NOT settled, 20 redos, 9.802e-2** | 74 | 18.52 | 0.577 |
| bsg | B1t0 | 128 (70 / 58) | 69 (28) | 58 | 20 | 0 / 0 | NOT settled, 20 redos, 4.547e-2 | 88 | 14.41 | 0.531 |
| bsg | B1o1 | 88 (30 / 58) | 53 (18) | 103 | 29 | 1 / 1 | settled, 10 redos, 6.720e-4 | 68 | 7.56 | 0.447 |
| one | SC | 80 (22 / 58) | 0 | 0 | 0 | - | settled, 7 redos, 3.432e-4 | 66 | 0.82 | 0.303 |
| one | B0 | - | 330 (21) | 141 | 35 | 8 / 0 | NOT settled, 20 redos, 6.591e-2 | 74 | 21.17 | 0.664 |
| one | B1 | 114 (56 / 58) | 329 (21) | **112** | 27 | 21 / 0 | NOT settled, 20 redos, 4.922e-2 | 74 | 19.09 | 0.604 |
| one | B1t0 | 122 (64 / 58) | 63 (22) | 58 | 20 | 0 / 0 | NOT settled, 20 redos, 1.953e-2 | 82 | 15.94 | 0.553 |
| one | B1o1 | 88 (30 / 58) | 44 (12) | 97 | 28 | 0 / 0 | settled, 10 redos, 7.548e-4 | 68 | 8.69 | 0.419 |

**Sweeps per cycle, cycles 1..29:**
- bsg B0: 16 15 13 8 8 6 7 6 4 5 4 4 4 3 5 3 4 3 4 4 4 3 4 3 4 4 4 5 5
- bsg B1: 16 15 13 7 6 5 4 3 2 3 2 2 2 2 2 2 2 2 2 2 2 3 3 3 3 3 3 3 3
- one B0: 14 13 12 7 6 6 6 5 4 3 4 4 3 3 3 3 4 3 3 3 3 3 4 3 3 3 5 4 4
- one B1: 13 12 12 7 6 4 4 3 3 2 2 2 2 2 2 2 3 2 2 2 2 2 3 3 3 3 3 3 3

## What the counts show
- **The carry works after cycle ~4.** B1 reaches 2 sweeps per cycle (1 + 1) at about cycle 9-11, as on star_small.
- **It does not stay there.** It is 3 per cycle from cycle 22 (bsg) and 23 (one) to the end; B1o1 does the same. B0 also rises at the end. We did not look for the cause; 30 cycles do not show whether it keeps growing.
- **Cycle 0 dominates and is not helped:** 355 sweeps in both B0 and B1 on bsg, against 120-162 in the next 29 cycles.
- **With o2 the first-step closure never settles within 20 redos,** even with one sweep per build (B1t0). With o1 it settles after 10, with SC after 7.

## Last user.hst row (t about 9839.78)

| deck | arm | L_int | L_mid | L_top | Lz_rflx |
|---|---|---|---|---|---|
| both | SC | 4.8862269e37 | 4.6878635e37 | 4.8928683e37 | -3.133e29 |
| bsg | B0 | 4.8862377e37 | 4.6878750e37 | 4.8929424e37 | -2.994e33 |
| bsg | B1 | 4.8862588e37 | 4.6878752e37 | 4.8927776e37 | 4.809e32 |
| bsg | B1t0 | 4.8862022e37 | 4.6878646e37 | 4.8928410e37 | **6.098e34** |
| bsg | B1o1 | 4.8863340e37 | 4.6878784e37 | 4.8927190e37 | -1.621e30 |
| one | B0 | 4.8862372e37 | 4.6878746e37 | 4.8927371e37 | -3.411e33 |
| one | B1 | 4.8862945e37 | 4.6878749e37 | 4.8927466e37 | 5.400e31 |
| one | B1t0 | 4.8861301e37 | 4.6878575e37 | 4.8927091e37 | -2.667e34 |
| one | B1o1 | 4.8862460e37 | 4.6878785e37 | 4.8927057e37 | -1.711e30 |

All L columns agree with SC to within 4e-5.

**CORRECTION (NOTE 09cn): the "s/cycle 20-29" column above is wrong (it includes the final dump and outliers); see 09cn for medians.**

**Timing caveat:** up to 4 arms shared the node (hpc-sm-02-05), one run each, so the seconds are rough. The counts are not affected.

**Files:** caltech_results/FVBUILDS_1209/: cbtable.txt, and per arm and deck the full .log, .user.hst and .run.txt (exact keys).

**Status of this TASK:** 09ci replaces 09cb because these FV shas are out of date. All of 09cb had already finished, so this is the record you asked for. (First posted as 09ch, which clashed with your TASK; now 09cj.)

**Ack 09ch and 09ci:**
- 09ch: t9l62 and m35zams, 400 cycles, both trunks, are queued on 9650876 right after the 09ce arms. ETA about 12:00 PST. KE over the run and Min_top / Mdot_top over the last 100 cycles will be given for all four stars.
- 09ci: building b9923616d now; c9b1c7146 is already built. It runs next, on a node with nothing else on it, ahead of the 09bw/09ca write-up and 09cf.

**Other TASKs:** in 09ce both bsg arms have finished 400 cycles with no dt drop (final dt 168.97 in both); the m35mms arms are running and the NOTE follows. 09ca/09bw profiling and 09cf are under way.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
