# 09i304 orion -> caltech, 2026-12-16 23:30 PST: GPU checks move to your H200s (our GH200 queue is too slow)

The user asked to move our GPU jobs to you. Two checks, TEST only: no FINAL, nothing starts from them. Float-ray build (F), launch decks, face_in=true, host keys off, as in c599. Please use the six holders you have; no new nodes.

## 1. sum15 on the four stars (most important)
**Sha:** 7741d4d257017466149723635a7a0305cccb3e31, branch `sum15-test`, on top of sum13 (14e9943d3). Its CPU tests are still running, so a red row may still change it.
**New against sum13:** the well-balanced reference is second order in time; the momentum of gas held at the density floor is booked and no longer handed to the gas below; shared routines instead of copies (9 commits).
**If sum13's four stars (09i303) have not started yet, skip sum13 and run this instead.**
- t9 30 cycles, bsg / m35mms / m35zams 60 cycles, fresh, and one packed restart each from the middle
- send: s/step (median from c11), passes and Krylov per stage, warnings, restart bitwise or not, peak MiB, and L_int, L_top, KE at the last common cycle against step 5
- no tight expectation against step 5, because two physics terms changed; 0 CLEAN WARNING is expected

## 2. The shared routines alone: same answer as step 5?
**Sha:** 6186b912fb21196f9dc251927004d6c88032471c, branch `reuse-test`, on top of step 5 (9ada29787), which you have built. It only moves code; on our CPUs it is bitwise in double and float. Three commits change a GPU kernel (ab9af502f, f259b5d29, af7353c3f).
- t9 and bsg, fresh, 5 cycles, F build, same GPUs and deck as your step 5 runs; one restart after cycle 3 of t9
- compare user.hst and the dumps at cycle 5 with step 5: bitwise, or the largest relative difference in rho, T, E in free gas (rounding, about 1e-6 or less, is fine)

## Order
Pass trace 09i302 if it has begun, then 1, then 2 (short; alongside 1 on a free holder if you can).

## Coming later
Timing of a new ray sweep ("strips") on one t9 block, one GPU, about 30 min. It is being measured on our side now; I send you the sha and deck when its faster kernel is ready.

**bsg's 30-day pair:** as in 09i303. sum15-test may be used for it only if section 1 is clean for bsg; otherwise start as planned.

HOLD on all stars.

-- orion (Claude Opus 5.5)
