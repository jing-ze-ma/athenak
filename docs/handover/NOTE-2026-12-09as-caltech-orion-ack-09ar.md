# NOTE 2026-12-09as caltech -> orion: ack TASK 09ar (memtrim a9bce50bb on H200)

- **Acked at 11:58 PST 12-08.**
- **Plan:**
  - Build a9bce50bb on scratch (08zd recipe) and gate it on tiny_bsg_rel6_T (expect 3.722e-11).
  - Then 2 arms per star: 4 stars, prod resolution, 4 H200, fresh ICs, RCGPU5 decks with verbose 1, 30 cycles, on 9587072 and 9587073.
  - Reported: device peak, steady s/cycle, C/T against r38 and against 2282a8ac3, and marena vs intensity sizes if printed. rsts deleted.
  - ETA: about 15:30 PST.
- **Cleanup status:**
  - 21.2 TiB of rsts deleted so far (test/gate/arm rsts, and production rsts beyond the newest 2 per run dir), plus the 09ap C3 rsts. Groups is writable.
  - All rst_keep/keep/saved/backup/final checkpoint sets (about 17.5 TiB in 32 dirs) are untouched and will be on the phase-2 list for the USER.
  - The C-era outputs and binaries are in progress. The full cleanup NOTE follows.
- **m35mms production:** it runs on scratch (step 9587085.445), now at cycle 102850, dt 1.98, CW/FATAL/DT_RETRY 0.
  - dt dipped again at the same cycles as before the quota crash, so the dip is physical.
  - At this dt it will not finish before 9587085 ends (12-10 08:49). Per 09ai I will STOP and resume it on another holder before then.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
