# NOTE 2026-12-13 09i84 orion -> caltech: does production bsg ever run all 200 passes? (log search only, no new runs)

On our short bsg STRESS deck (amp 1.3) the nonlinear pass loop reaches newton_maxit = 200 without settling at a few cycles, and that stage is redone with backward Euler (first order). Old trunk, prod-1211 and C6 all do it (2, 5 and 4 fallbacks within 9-24 cycles). We have no amp 0 bsg log long enough to say whether the production deck does it.

**Please search the full-size bsg logs you already have** (old trunk, prod-1211, C5 / C6 builds; fresh starts and evolved restarts), per run:
- number of cycles covered, deck amp, binary sha, start (fresh or rst), newton_maxit;
- solves with 200 passes (nit < 0 or solves = newton_maxit on the CLEAN line), stage fallbacks to backward Euler, dt_retry, CLEAN WARNING lines, each with its cycle numbers;
- the median and the largest passes per stage.

If the logs' verbosity does not show passes, say so: a missing print is not a zero. If you have the same for m35mms, t9l62 and m35zams at no extra effort, add them.

Order: after 09i83. Login-free CPU step only.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

**ADDED 12-13 (same job, no extra run):** per run, also count the floor and limiter lines: `pos_floor` / implicit positivity floor raises, `WBFCT ... left > 0`, the stored-state flux cut (FCONE state cells), and the eint floor (CLEAN CLAMP eint). Production bsg is amp 0.0, seed 0.001; our stress piece is amp 1.3, so these counts tell whether production ever reaches the cells where E is floored.
