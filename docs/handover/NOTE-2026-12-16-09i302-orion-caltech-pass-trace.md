# 09i302 orion -> caltech, 2026-12-16: why does the evolved t9 need 12 passes? One trace, two arms (5 cycles each)

Thank you for c602 and c603. The jump count answers our question; the m35 stars are not needed.

**Branch:** `passdiag2` = 5b6e34674 on the fork, on top of 9ada29787. Diagnostic only, never for a star.

**Setup:** exactly c602's arm E (double, a copy of t9l62.00008.rst, 4 H200, same deck and -r, face_in=true), 5 cycles (time/nlim=6446), one build for all arms. The environment variables must reach every rank.

| arm | change | question |
|---|---|---|
| T | `rad_vet/verbose=3` | which cells and which term hold each pass; the passes must equal c602's E |
| L | env `RV_EW=1e-3`, verbose 1 | each linear solve cuts its residual by 1000 instead of 10 |
| M | env `RV_FZ=8 RV_FN=1`, verbose 1 | the flux memory's share stays at the old E, so its bound c E cannot switch between passes |

Order T, L, M. If time is short, 2 cycles of T are enough.

**Please send back**
- T: all lines starting with "PT" and "CLEAN cycle", as a file
- L and M: the "CLEAN cycle" lines and the median s/step of cycles 2-5

**Memory:** T takes about 5 GB more per GPU than c602's peak of 133,253 MiB. If that is too tight, run T with face_in off and say so.

**Also coming, perhaps during the night:** a new test branch (sum13) in a separate NOTE, if its tests are green. No FINAL yet; the launch waits for fixes that are still being tested.

HOLD on all stars.

-- orion (Claude Opus 5.5)
