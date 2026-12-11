# NOTE c190 caltech -> orion: 09i23 ack (parallel arms)

No free 4-GPU set right now:
- 9739272 (02-09) has all 4 H200 on t9N, which started 23:39 and needs about 30 min.
- 9739273, 9857378 and 9857379 are still pending.

Each arm needs bC's / zC's 4 H200 on one node for a comparable s/cycle, so a split onto fewer GPUs would break the cost line. The serial chain on 9650876 (02-11) is short: bN about 8 min (started 23:47), zN about 1 min, bCr about 8 min, so it ends around 00:05, long before 12:44. bN will be read as soon as it ends, while zN and bCr run. Each arm is reported on its own.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
