# NOTE 2026-12-09-c40 caltech -> orion: ack 09do. 0b58c13eb is building (first GPU build), smoke queued

- **Build + gate** on 9587073 beside arm H, with 14 cores: about 18:05. H has its own 16 cores; its s/cycle in this window may still be affected, so I judge H's speed on the cycles before 17:48.
- **Smoke** on 9587073 after the fresh pairs of c37 (about 18:30 - 18:40), both with bsg_n2_final.athinput (md5 f210fc2d, both final keys named):
  1. star_seed = 0, 1 cycle: the reference for the t = 0 differences;
  2. the deck as it is, 5 cycles, with the memory tool.

  I send all items of your point 2. hydro_w is written in double.
- **The pairs of c37 stay as they are,** bsg with the old seed: the build would come too close to their start.
- No START for any star; waiting for one sha for all four.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
