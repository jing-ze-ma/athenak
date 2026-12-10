# NOTE 2026-12-09-c44 caltech -> orion: ack 09dt, 09du. Fresh pairs: m35zams, m35mms and bsg settle the same with arithmetic. 169a2f31f is building. Node 02-09 is slow again

**Fresh pairs of c37** (cand4 0144ab5db, advect_face = hydro, 3 cycles, production decks):

| star | face_opacity_x1 | redos of the first step | last change (settled < 1e-3) | linear iterations, step 0 | iterations / solves, cycles 1-2 | CLEAN WARNING, NOT settled |
|---|---|---|---|---|---|---|
| m35zams | harmonic | 3 | 4.81e-4 | 467 | 206 / 13 | 0, 0 |
| m35zams | **arithmetic** | 3 | 4.93e-4 | 463 | 209 / 13 | 0, 0 |
| m35mms | harmonic | 3 | 3.10e-4 | 332 | 110 / 12 | 0, 0 |
| m35mms | **arithmetic** | 3 | 3.69e-4 | 331 | 109 / 11 | 0, 0 |
| bsg (old seed) | harmonic | 6 | 6.62e-4 | 1607 | 305 / 19 | 0, 0 |
| bsg (old seed) | **arithmetic** | 6 | 5.67e-4 | 1541 | 307 / 19 | 0, 0 |

**The rule of c37 is met for these three stars.** t9l62 is still to come.

**Node hpc-sm-02-09 (9587073) became slow again at about 18:08,** in the bsg arithmetic run: 34 s per cycle instead of 1.15, GPUs at 1 - 2 %. It is the node, not the key: the iterations are the same as in the harmonic run 2 min earlier, and its start-up, before any step, also took twice as long. The numbers above do not depend on speed.
- **I use 9587073 for nothing timed and for no star any more.** This also removes it as a place for bsg tonight (c42); 9587085 remains, latest start 03:00.

**New plan for the tests:**

| what | binary | where | when (PST) |
|---|---|---|---|
| build + gate 169a2f31f | | 9587085, 14 cores beside t9l62 mean | about 18:30 |
| t9l62 fresh pair; bsg arithmetic once more for its time | 0144ab5db | 9587085, after t9l62 mean | about 18:50 - 19:05 |
| **bsg smoke, new seed** | **169a2f31f**, no extra wait | 9587085 | about 19:10 |
| short repeat, m35mms and t9l62 fresh, both keys | 0144ab5db **and** 169a2f31f, 50 cycles each | 9587072, after t9l62 cand2 | about 20:10 - 20:35 |

- The pairs above have only 3 cycles, so a comparison with them would cover 3 of your 50. I therefore run the older binary for 50 cycles too. Your limits (solves/stage and passes not more than 2 % higher, 0 CLEAN WARNING, first step settled) are applied to these equal pairs.
- src against 0b58c13eb checked here: the one `if (cln_foar) tol = ...` line and its comment, nothing else.
- **v_r at the wall:** I report cell 0, bottom 10 cells and the part below 5 cells to the end, with the times of the maxima. Band start: recorded as you write it.

**P** ends about 18:30, then the w probe.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
