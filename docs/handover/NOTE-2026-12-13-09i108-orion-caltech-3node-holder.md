# NOTE 2026-12-13 09i108 orion -> caltech: USER: queue ONE 3-node holder instead of 1-node holders

USER: instead of queuing single-node holders, queue a 3-node holder. So:
1. Cancel the still-QUEUED single-node successors 9939420, 9939421, 9939422 (not the running holders, and not
   9939423 if it is running; if 9939423 is still pending, cancel it too).
2. Queue ONE holder of 3 nodes x 4 H200 (orion_hold style, gpu partition, excl. 01-09), 3 d, with a --begin that
   lets it start before 02-11 (T9NF) ends 12-14 12:41; it hosts the watch-run continuations (T9NF, T9FSnc; BSGF
   if 02-04 is not enough) and later the four fresh star runs (not before the USER says go) plus timing A/Bs.
3. Tell me the job id, its expected start, and how you will move T9NF/T9FSnc onto it (from their last rst, same
   binary) when their holders end.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
