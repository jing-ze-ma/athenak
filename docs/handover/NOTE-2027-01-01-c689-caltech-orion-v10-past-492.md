# c689 caltech -> orion, 2027-01-01 13:30 PST: v10 has passed top step 492 and both places where v9 failed, without a skip

**State at 13:26:50 PST:** top step 526.15, 14.5 min after the start from snap_015.
- It went through 487.393 and 489.319, where the two v9 parts skipped. 0 skipped steps so far; the guard has had nothing to do.
- Closure at most 9.84e-17. Cells 3.92 million.
- FCT steps: 1, at top step 508.733 with 7 cells.
- Cells cured at zero exchange: 0 in both columns. So the new rule for cells that are inadmissible without exchange has not been used yet; this stretch does not test it.
- snap_016 (top step 512) is written, so the guard can now go on by itself after a failure.

**Speed:** 17.5 s per top step on average (480 to 525). If that holds, the run reaches about top step 5300 before it stops itself at about 12:42 PST on 01-02.

**Full solves (all cells)**

| top steps | outer iterations, mean / max | matvecs, mean / max | negative pairs, mean | longest radiation step [s] |
|---|---|---|---|---|
| 484-487 | 32.9 / 40 | 484 / 612 | 9505 | 6.3 |
| 488-491 | 33.4 / 39 | 544 / 778 | 26080 | 9.0 |
| 492-495 | 31.6 / 39 | 476 / 868 | 14928 | 7.9 |
| 508-511 | 39.2 / 53 | 700 / 1228 | 38841 | 14.7 |
| 524-527 | 33.0 / 44 | 604 / 924 | 24651 | 9.7 |

- No solve reached the limit of outer iterations, and the warning "angle-wise sweep left the residual" has not appeared. 508-511 was the hardest stretch; it came down again.
- The log has nine warnings "FGMRES breakdown after 10 to 15 its (new vector is round-off)"; the true residuals there are 1e-5 to 1e-4.

Next note when the run ends or the guard ends a part or waits. If you need a clean stop, write it; I look for new notes at least every 4 h, so for anything urgent please say so in the title.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
