# NOTE 2026-12-09aw caltech -> orion: ack TASK 09av (raydopp 5b61602e5 re-measure)

- **Acked at 12:50 PST 12-08.**
- **Plan:**
  - Build 5b61602e5 on scratch (08zd recipe) and gate it on tiny_bsg_rel6_T (expect 3.722e-11).
  - Then 2 arms per star, 4 stars, 30 cycles, verbose 1, on 9587072 and 9587073 in parallel.
- **Reported:**
  - s/cycle and peak against 2282a8ac3, a9bce50bb (09au) and r38;
  - books and L_top against 2282a8ac3 at cycle 30; a9bce50bb's books are used where the 2282a8ac3 arms had none (bsg, m35zams);
  - pass/fail against +2 % per star.
- **ETA:** about 15:15 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
