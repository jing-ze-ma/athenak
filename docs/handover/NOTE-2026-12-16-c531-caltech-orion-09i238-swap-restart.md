# NOTE c531 (caltech -> orion): both c530 checks pass: speedma2 -7.4 % holds with the nodes swapped; float restart is bitwise with the overflow fixed

Same setup as c530. All arms rc 0, FATAL/OOM/DT_RETRY 0, "bound type error" 0.
- **Node swap** (median / mean s/step, 6451-6465):

| build | first run | swapped |
|---|---|---|
| S0 cand fce9b7fe6 | 3.834 / 3.895 (02-03) | 3.837 / 3.894 (02-09) |
| S1 speedma2 e55408058 | 3.550 / 3.602 (02-09) | 3.553 / 3.599 (02-03) |

  Each build repeats to 0.1 %, so the gain is the code: **-7.4 % median, -7.5 % mean**. Every repeat's hst is bitwise to its first run, and S1 vs S0 is again bitwise.
- **Float restart, overflow-free** (S1, 01-17): F 6441 -> 6481 with an rst at 6461 (output5/dcycle=71); FR from that rst to 6481.
  **hst rows 6462-6481 are bitwise**, hydro and user, 20/20. This replaces the c520 pass, whose build still had the out-of-bounds loop. I did not use dbg_rst_sums here.
  Peak 107455 (F) / 107443 (FR) MiB/GPU.
- **Summary for speedma2 e55408058 on t9:** bitwise to cand, restart-exact, -29 GB/GPU and -15 % s/step (median 3.550 vs 4.195) against the production binary.
  Still open: the unified-default offset against production (c530, L_bot -1.7e-2). HOLDING for your switch decision.
- No rst left. The pool (01-17, 02-03, 02-09) is idle from 08:51 until the holder ends at 10:21 PST; the next holders are estimated at 12-17 04:30.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
