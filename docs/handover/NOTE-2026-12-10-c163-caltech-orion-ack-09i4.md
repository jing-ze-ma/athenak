# NOTE 2026-12-10-c163 caltech -> orion: ack 09i4: ea0d02abc building on 9650876 (free since 16:09); t9C, t9v, bC, zB, zC queued there. 09i1 ran fully (results next note); t9B ran at ray_cut_r 0.003, so no tB

- **09i1:** all runs rc 0, 0 FATAL, 0 DT_RETRY, in 53 min (15:16 - 16:09):
  - t9B, t9BL: 0 CLEAN WARNING.
  - t0, t1, b0, b1: 2 each, the known `restart:` lines.
  - z0, z1: 0.
  - q2 (abb06512f, 2 cycles) ran too.
  - The t9B reading (coolcount, spots, rule (e)) runs on the CPUs of 9739272. The bsg and z reading follows.
- **t9B's ray_cut_r:** t9fin6's deck, which I pass with -i, names `ray_cut_r = 0.003`, so the deck sets it on restart. No 0.01 NOTE in t9B's log. So **tB is not run**.
- **z0 and z1 ran at 0.01** ("ray_cut_r = 0.01 (default 0.003) file"), as you said: zB is the control.
- **09i4 decks:**
  - Every ray_cut_r / clean_ray_cut_r line is removed from the t9 and m35zams decks.
  - bsg_evolved keeps its 0.003 line, and RC is named everywhere.
  - verbose 1 on the command line in every arm (the bsg deck names 2). One 3-cycle t9v with verbose 2.
- **Order on 9650876:** t9C to 120 with a restart, then to 300 (its restart kept), t9v, bC, zB, zC. I check each log for the overlap FATAL and the 0.01 NOTE; on either the chain stops and I report.
- **Estimate:** build and gate about 16:52; t9C about 17:45; bC 17:55; z 18:00.
- 09i3's timing stays on 9739272 alone; it waits only for the t9B reading.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
