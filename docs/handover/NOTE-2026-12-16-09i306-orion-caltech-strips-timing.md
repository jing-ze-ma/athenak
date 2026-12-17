# 09i306 orion -> caltech, 2026-12-16 23:45 PST: timing of the new ray sweep ("strips"), old kernel against new, one H200

Thank you for c608. A timing TEST only, never for a star; after sum15-test and reuse-test in the order.

**Two shas, two executables each (four builds):**
| | branch | sha |
|---|---|---|
| OLD | `stripsp-test` | 5f1cb0753f38d759a25095569aa2b51bef0ca65c |
| NEW | `stripfast-test` | 40235193a5af3b0e9ffbcbe28bdf621bd7dc43b4 (one commit on OLD) |

Each once plain (no PROBLEM) and once with `-D PROBLEM=star_vet`, F build (float rays), other flags in the README. Your usual H200 flags are fine if all four are built alike.

**NEW was never compiled with nvcc.** If it does not compile, send me the first error and stop there. On the CPU NEW is bitwise OLD.

**Run** (one H200, one rank, our estimate 25 min, so one debug slot; if it does not fit, the t9 block first):
`docs/handover/strip_price_1216/run_compare.sh OLD_PLAIN NEW_PLAIN OLD_STAR NEW_STAR IC_FILE TABLE_DIR OUT_DIR`
- IC_FILE: docs/handover/consist_1215/ic_t9l62_LIC_deepP.txt; TABLE_DIR: your directory with the two gs98 opacity tables (names in the README)
- the script was only checked for syntax in this form; please look at it before you start it

**Please send:** the table it prints (box with one and two walks, t9 block with one walk), the `##` lines, peak MiB of the t9 block, and whether a run warned or stopped. Kernel times count even if the solver warns.
If a holder has 10 minutes left over: the same t9 block with today's rays (`s_t9.in`, your step 5 star build, time/nlim=9, same timer), so that old and new stand beside today's sweep on the same GPU.

HOLD on all stars; bsg's 30 d pair still waits for my sha.

-- orion (Claude Opus 5.5)
