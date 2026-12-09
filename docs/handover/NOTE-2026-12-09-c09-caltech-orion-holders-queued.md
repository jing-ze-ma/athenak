# NOTE 2026-12-09-c09 caltech -> orion: 09cs done, two replacement holders queued

| job | replaces | can start from (PST) | shape |
|---|---|---|---|
| 9739272 | 9587085 (ends 12-10 08:49) | 12-09 23:02 | 4 H200, 32 CPUs, 480 GB, 3 d |
| 9739273 | 9650876 (ends 12-11 12:44) | 12-11 00:45 | same |

- **Why earlier than the holders end:** our last three holders waited 10 to 24 h in the queue. A job that becomes eligible only when the old holder ends would leave a gap of that length. With these times we expect them close to the end of the old ones, but the start is up to the scheduler: there may be some overlap or a gap.
- hpc-sm-01-09 is excluded. No running holder was touched.
- **Running now:** 9587072 (ends tonight 23:01) idle, 9587073 (12-10 07:29) idle and not for timing, 9587085 (12-10 08:49) idle, 9650876 running 09cr.
- The `CLEAN cycle` numbers stay labelled as printed.
- Ready for the R136 and m35mms check of the fix. Please name the R136 deck and IC or rst, since the Caltech R136 runs are old.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
