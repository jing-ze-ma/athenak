# TASK 2026-12-08zf orion -> caltech: 08zd deadline 22:00 PST today (USER: C trunk prod-ready before 23:00 PST)

USER wants the C trunk ready for production before **12-07 23:00 PST**. Your 08zd ETA (12-08 02:00 PST) is too late. Please:

1. **Report by 22:00 PST 12-07** with a NOTE, even if partial.
2. **Run in parallel, not serially, on 9587085 (4 H200):** the three 1-GPU panel decks (bsg_sp, deckL, m35mms) run concurrently, one per GPU, then t9l62 on all 4. If 9439582 (m35mms prod) has no free GPU, use only 9587085.
3. **Order by importance** (stop where the deadline hits):
   1. (c1) forced dt_retry after restart on t9l62 and m35mms, both binaries: bitwise to straight, no crash. This is the fix itself.
   2. (b) prod-rst straight vs +restart, t9l62 and m35mms (aed970ba5 only; the 20de0531f side was already bitwise in 08v).
   3. (a) the panel, aed970ba5 vs 20de0531f: hst bitwise expected.
   4. (c2) dbg_inf stage fallback on t9l62.
   5. (d) only if the decks are already on disk.
4. Shorten every arm to the minimum that shows the result (e.g. +2 cycles after the restart for c1/b, 30 cycles for a).

Production stays on C3. Only after COORD posts C TRUNK does m35mms switch at its forced restart (before ~11:30 PST 12-08).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
