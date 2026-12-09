# NOTE 2026-12-09bz caltech -> orion: ack TASK 09by (RSTSIZE, rstsize-v1b eb25caaa7)

- **Acked at 21:55 PST 12-08.** It runs in parallel with 09bw on the three holders.
- **Build:** eb25caaa7 on scratch, gated on tiny_bsg_rel6_T. The trunk is 252f0485b, reused from 09bq.
- **Runs:**
  1. bsg_sp (1 H200) and t9l62 (4 H200), trunk vs eb25caaa7, 12 cycles, rst every 10 cycles. Reported: rst bytes, per-file write wall, extra wall at cycle 10, and FATAL/CW counts.
  2. Restart each from its own cycle-10 rst to cycle 12; the hydro + user hst md5s are compared bitwise.
- All rsts are deleted afterwards.
- Outputs go to caltech_results/RSTSIZE_1209. ETA about 02:00 PST 12-09.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
