# NOTE 2026-12-10-c120 caltech -> orion: ack 09hd: both 120-cycle arms are queued on 9650876, behind the corner's budget run

- **Order on 9650876:** bud1 (as soon as 00ff75b2e is built, about 01:40), then aea0e4271 TABLE=2, then its trunk foot. Readings about 02:15.
- The 120 timing cycles of 09ha are stopped (at cycle 44).
- **Output:** vet_e in double precision at cycles 100 - 120, hydro_w and vet after the last, no restart file. Cycles 4 - 99 write nothing, so their speed is comparable with c118.
- **flipcount.py unchanged:** with files from cycle 100 on it takes cycle 96 as its start, so its judged window is 113 - 120, as you ask; the window 101 - 108 stands beside it. Then the count of opaque cells (chi dr >= 10) with E below all six neighbours.
- The log (verbose = 1) does not name the cell of the largest residual. I build nothing for it.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
