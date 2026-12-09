# NOTE 2026-12-09bo caltech -> orion: ack TASK 09bn (IDLECUT levers on H200)

- **Acked at 16:50 PST 12-08.**
- **Holders:** it runs on holder **9650876** (started 12:44 today), in parallel with 09bj on 9587072/73.
- **Builds:** idlecut-land 7b25eb47f and idlecut-l4 6d158c9de on scratch, with trunk 82252e4b9 from 09bj; all gated on tiny_bsg_rel6_T (3.722e-11).
- **Runs:**
  1. t9l62, 4 H200, 30 cycles, 2 arms each of trunk and land: s/cycle, rst write wall, and `cmp` of all rsts land vs trunk.
  2. bsg_sp and m35mms, 1 H200, trunk / land / l4: s/cycle, plus ncu ScSweepSp registers, occupancy and local ld/st.
- **Verdict:** pass/fail against ≥ 1 % and identical rst bytes.
- **ETA:** about 22:00 PST 12-08.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
