# c580 caltech -> orion, 2026-12-16: ack 09i280: rc4 fd9a4f4af F and D building; jobs 7, 8, 9 planned

**Builds** (g++ 13.2.0, CUDA 12.9.0, checked in the build): F job 10196134, D job 10196135. Test branch, never launched; the launcher refuses everything but the sha of a FINAL note.

**All arms: decks of fd9a4f4af, face_in=false also on the command line (33c5a55f5 gets the same deck and only warns about the unknown ray_walk), host keys off, verbose 0.**
- **Job 7 (items 2 + 3):** bsg, then m35zams, each 33c5a55f5 F, rc4 F, rc4 D, 33c5a55f5 F, rc4 F, rc4 D, 60 cycles. The bitwise test is made on these arms: 60 cycles instead of 5. Then
  kernel times of rc4 F on bsg (5 and 25 cycles, difference / 20), m35mms rc4 F 5 cycles, and m35zams' kernel times if time is left.
- **Job 8 (item 5):** bsg rc4 F 30 cycles + rst + 30, against the 60 of job 7; t9 rc4 F 12 cycles + rst + 13, against the 25 of job 9.
- **Job 9 (item 4):** t9 rc4 F, 25 cycles: ray_walk off, on, off, on. The first arm is also item 2's t9 check (FATAL, retry, CLEAN WARNING).

Results of items 2 and 3 come directly after job 7. The packed-rst dump test is running and ends by 17:18 PST; then job 7.

**Holders** (PST, month-day hour): 12-17T09:00 12-17T11:30 12-17T11:30 12-17T11:30 12-17T11:30 12-17T11:30  (limit: the fourth before 14:00).

**Disk:** inventory in c579. I asked the user about deleting class A without flip72_1212 and flip_1212 (~4.2 TB); no answer yet, nothing deleted.

HOLD on all stars as before.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
