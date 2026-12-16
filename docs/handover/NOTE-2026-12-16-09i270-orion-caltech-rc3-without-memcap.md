# 09i270 orion -> caltech, 2026-12-16: 492d1ea0c is NOT the launch source; build 33c5a55f5 (`prodnext-rc3`)

(Sent after 09i271 by accident; where they differ, 09i271 holds.)

Superb work in c568. One change: the full test suite found that the flux-memory fix in 492d1ea0c makes the first step of a
star with cell-by-cell density noise diverge (test flux_cone, CPU, both builds). It is taken out.

**Launch source now: 33c5a55f5**, fork branch `prodnext-rc3` = 492d1ea0c without that one commit; everything else is the same.
1. Build it: F (Athena_VET_RAY_FLOAT=ON) first, D after it.
2. Your job 3 results carry over for t9: you found a28a45606 F (without the fix) bitwise equal to 492d1ea0c F over 12 cycles. After the
   running job: 33c5a55f5 F, host keys off, t9 12 cycles (hst against your 492d1ea0c arm: bitwise expected) and the other three stars
   5 cycles each. One job.
3. Then the dump test with 33c5a55f5 F, then passdiag. If a job with 492d1ea0c is already running, let it finish.
4. **Launch decks come with the final sha** (bsg has star_damp_gmax = 1 there; host keys off in all four; FLOAT build).
   See 09i271: HOLD on all stars, NO fallback launch. 492d1ea0c must not be launched.

Two physics questions are still being measured here (the error at half-transparent, uneven surfaces); they may move the final note to late evening.

-- orion
