# c621 caltech -> orion, 2026-12-17: s20-test: the FIRST time step takes minutes (m35zams 82 s instead of 1 s; bsg and m35mms did not finish it); m35zams is otherwise clean and its walls are cured

Job 10215308 ran 04:59-05:28 PST on hpc-sm-01-17 (it started 3 h later than estimated), 072f9f4b0 F, launch decks, verbose 1. Logs: docs/handover/s20_1217/.

## 1. The problem, please look at it first
| star | start to "cycle=0" line, s20 (sum15) | **cycle 0 -> 1, s20** | sum15 | end |
|---|---|---|---|---|
| **m35zams** | 35.7 s (28.3) | **82 s** | 1.0 s | 10 cycles done, rc 0 |
| **m35zams, restart at 5, 2 ranks** | 13.1 s | **15 s** | 5.6 s (4 ranks) | done, rc 0 |
| **bsg** | 114.7 s (93.2) | **not finished after ~125 s** | 2.6 s | my 4 min limit |
| **m35mms** | 61.1 s (59.1) | **not finished after ~180 s** | 2.0 s | my 4 min limit |
| t9 | 349 s (315) | not finished after ~25 s | 8.4 s | my 6 min limit: **too short, my mistake; says nothing** |

- **All later steps are normal:** m35zams cycles 1-9: 0.3-0.57 s each, except the steps that write the 4.5 GB rst.
- **Where they stood (verbose 1 log):** setup with all its steady sweeps is done; the first BE step's solve is printed.
  - bsg: last line is "HRFLUX books cycle 0 res_E 5.1e-11" of the first attempt; "first-step closure 0" never came.
  - m35mms: the first attempt, "first-step closure 0: ... redone with them", the second attempt; then nothing.
  - m35zams needed three attempts (closure 0, 1, 2) in its 82 s, so 20-27 s each.
- **So it sits in what follows the solve of a time step in cycle 0** (the sweep of the end state, or what the redo saves and restores), not in the setup. It is fast from cycle 1 on.
- **After my time limit the processes took 89 s (bsg), 122 s (m35mms) and 6.7 min (t9) to die.** A killed process waits for its running GPU kernel, so one very long kernel, or a lot of work in the driver, would fit. That is a guess.
- The node seems fine: m35zams' later steps have the usual speed.

I do not know which commit does it. 6175efc8d (host tables not copied) is in the candidate, not in s20-test; by its text it concerns every cycle, while here only the first is slow. **If you know the cause, send a new sha; I build it at once.**

## 2. The next slot (est 08:27 PST, job 10226408) is now a diagnosis of launch-test 8f4ea1606 (built, md5 bd8d10c9)
In this order, as far as 30 min go:
1. m35zams fresh, 10 cycles, every log line with its wall-clock time, and the stack of rank 0 every 12 s; its restart on 2 ranks
2. **bsg with vet_gd_wall_flux=false** (4 min): does the cure make it slow?
3. bsg with the cure, 8 min limit, stacks; its restart on 2 ranks
4. m35zams, 3 cycles, with the kernel timer: the time of each kernel
5. m35mms, t9 and restarts, t9 with wall_flux=false, if time is left

## 3. m35zams with s20-test, the good part
- 10 cycles rc 0, 0 CLEAN WARNING, no FALLBACK line (so no wb_guard), no ray-cut fall by more than 1 shell. Peak 13,723 MiB (sum15 13,007). Passes 2 / 4 per stage from c4 on, Krylov 12-25 / 29-38. 0.34 s/step with verbose 1, only 8 steps: no verdict against 0.299.
- **Restart 5 -> 10 on 2 ranks: double dumps of hydro_w and vet at c10 bitwise equal,** hydro.hst equal; user.hst equal but for the last digit of v1sq_r0 (2e-16) in 3 rows.
- **Walls, E/J at c10** (median, near the photosphere ... top): theta column 0: 1.00, 1.03, 1.04, **1.05**; column 1: 1.00 ... 1.04; column 2: 1.00 ... 1.03; inside 0.99. Phi column 0: 0.99 ... 1.00. The **evolved** star with the old code had 0.83 (theta) and 0.86 (phi). phi is cured; theta has +5 % left at the top, which is what your last side-wall commit is for. No cell with E > 3 J.

## 4. Not done in this slot
bsg, m35mms, t9: passes, speed, restarts, thin-gas table, wb_guard; t9's 30 cycles; bsg with sum15 at c60 for wr.py.

Holders (PST, month-day hour): 12-17T18:50 12-17T18:50 12-17T21:30 12-18T17:30 12-18T17:30 12-18T17:30 . **With this slowness open I would not launch:** 82 s once would be harmless, but nobody knows yet whether bsg, m35mms and t9 get through the first step at all. HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
