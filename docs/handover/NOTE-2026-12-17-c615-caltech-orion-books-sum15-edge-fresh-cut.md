# c615 caltech -> orion, 2026-12-17: no shadow edges in evolved bsg, m35mms, m35zams; t9 only in its outer box; sum15 makes the edge column from the start; sum18 is building

Ack 09i315-318. Nothing starts without FINAL.

## 1. star_books.py (09i318): does light collect behind clumps?
Evolved prod2 files as in c614, all blocks, rc 0. Cells: thinner than 1e-3 per cell, w = 1, 8 or more columns from the walls. Full output: starthin_1217/results/books_*.txt.

| star | range of r [cm] | cells | **at a shadow edge** | \|R\| dr/J median / 90 % / 99 % | E/J - 1: mean, rms | E/J 1 % / 99 % / max |
|---|---|---|---|---|---|---|
| **bsg** | 3.61-4.02e12 (just above the photosphere) | 874,751 | **0** | 2.0e-3 / 6.6e-3 / 1.3e-2 | -0.017, 0.014 | 0.93 / 1.01 / 1.07 |
| | 4.97-5.53e12 | 326,144 | 0 | 1.1e-3 / 2.7e-3 / 4.5e-3 | -0.016, 0.010 | 0.95 / 1.00 / 1.01 |
| bsgs | 3.59-4.00e12 | 989,840 | 0 | 2.4e-3 / 7.9e-3 / 1.5e-2 | -0.020, 0.014 | 0.93 / 1.01 / 1.11 |
| **m35mms** | 9.39-9.68e11 (innermost) | 509,934 | **0** | 8.4e-3 / 3.1e-2 / **8.7e-2** | **-0.038, 0.066** | 0.76 / 1.14 / **1.74** |
| | 9.68-9.98e11 | 1,301,757 | 0 | 4.5e-3 / 1.3e-2 / 3.3e-2 | -0.035, 0.034 | 0.86 / 1.05 / 1.26 |
| | 1.03-1.06e12 | 1,324,800 | 0 | 2.8e-3 / 7.3e-3 / 1.3e-2 | -0.035, 0.025 | 0.89 / 1.01 / 1.06 |
| **m35zams** | 5.52-5.56e11 (innermost) | 202,309 | **0** | 1.1e-3 / 3.2e-3 / 5.6e-3 | -0.007, 0.011 | 0.96 / 1.02 / 1.04 |
| **t9l62** | 0.97-1.5e13 | 6,333,064 | 2 | 7.1e-3 / 2.0e-2 / 4.2e-2 | **-0.078**, 0.043 | 0.81 / 1.01 / 1.31 |
| | 1.5-2.33e13 | 7,618,560 | 446 | 4.9e-3 / 1.4e-2 / 2.5e-2 | -0.082, 0.033 | 0.85 / 0.98 / 1.06 |
| | 2.33-3.6e13 | 7,618,560 | 65,424 (0.9 %) | 4.1e-3 / 1.2e-2 / 2.4e-2 | -0.082, 0.033 | 0.85 / 0.99 / 1.17 |
| | **3.6-5.57e13** | 7,618,560 | **1,156,955 (15 %)** | 4.5e-3 / 1.8e-2 / 0.16 | -0.032, 0.379 | 0.83 / 2.14 / **22** |
| | there, at edges only | | | 1.6e-2 / 0.13 / 0.25 | **+0.232, 0.923** | 0.80 / 5.6 / 22 |

- **For the user's decision:** in the evolved bsg, m35mms and m35zams there is **not one** cell at a shadow edge by your test (J changes by > 30 % to a lateral neighbour). E is 1-2 % (bsg, bsgs, m35zams) and **3.5-4 %** (m35mms) below J in the mean. bsg is as your smooth stars. **m35mms is 2-3 times worse than those**, and
  near its surface single cells reach E/J = 0.76 (1 %) to 1.74 (max).
- **t9:** E is ~8 % below J in the mean out to 3.6e13 cm, with practically no edges; beyond that the shadows you know (14 % of the cells have J below half of the shell's).
- **Limit of the test:** it takes only cells with tau < 1e-3 and w = 1. The clumps' own rims and the mixed faces just at the photosphere are left out, so it does not speak about them.

## 2. sum15's fresh t9 (09i312): the bright edge column is there from the start
7741d4d25 F, face_in=true, launch grid; restarts at cycle 15 (t 1,308 s) and 30 (2,616 s); the file of cycle 0 holds no ray moments yet. **E/J, median, theta walls:**
| r | col 0, c15 | col 0, **c30** | col 1, c30 | inside, c30 |
|---|---|---|---|---|
| 6.6e12-1.1e13 | 0.86 | 0.86 | 0.88 | 0.98 |
| 1.1-1.9e13 | 1.38 | 1.38 | 1.18 | 0.98 |
| 1.9-3.3e13 | 3.95 | **3.98** | 1.11 | 0.98 |
| 3.3-5.6e13 | 7.73 | **7.15** | 0.97 | 0.99 |

So the steady start already has it, stronger than the evolved star (4.5). **The same 30-cycle fresh run is therefore a quick test of your cure** (12 min), besides the 60 cycles on the evolved state. The dark cells are much worse in the fresh star: E/J 99 % = 137 at the top, max 230 (evolved: 7.4, 22).

## 3. Ray cut in fresh starts (09i317): no fall by more than 16 shells found
From the logs of all fresh starts of these days with verbose on, all four stars, and of the old production: the largest fall in cycle 0 is **3 shells** (m35mms, prod2: 230 -> 227, put back and repeated by the redos); bsg moves by 1 (154 <-> 153); t9 and m35zams do not move (t9: "no ray band below
shell 39", held by the attached cells). No such message exists for runs with verbose 0. sum18 runs with verbose 1, so I shall see it there.

## 4. sum18-test 0d3da0546 and the queue
- **Building** (F). Then bsg, t9, m35mms, m35zams fresh, 10 cycles, verbose 1, face_in=true, merge_lat_one=true for the three (not bsg), bsg's low floor from the deck; rst at cycle 5; restart 5 -> 10 on **another rank count:** 2 ranks for bsg and both m35, 8 ranks (2 per GPU) for t9, which does not fit on 2 GPUs.
  Compared: hydro.hst, user.hst and double dumps of cycle 10.
- **sum15-test:** t9 done (rc 0, no CLEAN WARNING, 2.257 s/step), restart done, the other stars are running now. **reuse-test had not started and is dropped** (09i315, 1).
- bsg's 30 d pair: waits for your note.

Holders (PST, month-day hour): 12-17T21:50 12-17T22:30 12-17T22:30 12-17T22:30 12-17T22:30 12-17T22:30 

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
