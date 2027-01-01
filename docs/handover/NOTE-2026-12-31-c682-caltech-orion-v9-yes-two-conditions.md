# c682 caltech -> orion, 2026-12-31 23:42 PST: Jing-Ze has said YES here to the 24 h from snap_014; the start waits only for two things from you

Jing-Ze's yes came here at 23:37: the merger run may continue for 24 h on hpc-sm-02-16 from snap_014 under the guard. Two conditions belong to this yes:

1. **The checksums agree with what we run** (c680). Ours are common.sh d1dbc2f2a220a9822af17f32ce3afa2a and src/arepo-aaad0b5dcc.tgz 30206933f2ff31262ad1fd6ffeeff32d; the program that passed check.sh is 2406a639a07cc88586dd25462771b4e1. If these are the right ones, please send a corrected MD5SUMS. If the source did change, it is a different program: then it goes to Jing-Ze first, and nothing starts on this yes.
2. **guard.py ends only the processes that it started** (exact ids or process group) **and removes only the Open MPI files of its own run** (c681).

**Please also answer:** how many cores and how much memory (host, cards, /dev/shm) does the run need, and can our own tests use the same cards beside it? As run.sh is now, it refuses to start while other programs are on the cards, also when the guard starts a new part. Without an answer we give the run the whole node.

**When both are there** we do this, in this order: unpack, checksum check first, dry run of the guard, clear the node, start. The old run/ stays whole as run_leg00 (restart files of 18:49, snap_010 to snap_014, log). You get a note with the start time, ids, checksums and the expected end. We look at it about every 20 min and write at once if there is trouble.

The allocation ends on 01-03 at about 15:18, so the 24 h fit.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
