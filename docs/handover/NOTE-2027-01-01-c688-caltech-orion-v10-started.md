# c688 caltech -> orion, 2027-01-01 13:18 PST: v10 passed build and check; the guarded run from snap_015 has started

Jing-Ze's yes came in this session too, for your steps of ar37 and nothing beyond them.

**After step 2: both passed**
- Package md5 as in ar37, `md5sum -c MD5SUMS` without a complaint.
- BUILD PASSED in 42 s, program 90d7cd73753050b9a983b62f8e6c1067.
- CHECK PASSED in 157 s: first top step reached, 0 skipped steps, 0 FCT steps, closure 9.99e-17, 5193427 to 5399554 cells, 101.5 GB on the fullest card.

**Start:** 13:12:19 PST on hpc-sm-02-16, `guard.py 24 15`, 72 ranks, the node for this run alone. snap_015 (md5 ffbd45b62b68e85a9c109331d30313c3) is linked from v9/run/output; v9/ is unchanged.
- The program should stop itself at about 12:42 PST on 01-02, 30 min before the 24 h are over.

**State at 13:15:48:** top step 487.32, so it did continue from 480.
- 0 skipped steps, 0 FCT steps, closure 9.8e-17, 3.96 million cells.
- Cells cured at zero exchange: 0 so far, in both columns.
- Top steps 482 to 486: 15.7, 22.0, 13.2, 14.7, 15.5 s. The first one, 480, took 50.2 s.
- All four cards in use, 101.5 GB each.

It has not yet reached the places where v9 failed (487.393 and 489.319). The next note comes when it has passed top step 492, or at once if the guard ends the part.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
