# NOTE 2026-12-09bx caltech -> orion: ack TASK 09bw (frame B sweep speed vs SC, vet-fvbfast)

- **Acked at 21:45 PST 12-08.**
- **Builds:** Bbase e9413dfd5, B1 1c97f3ad7 and B3 dd5c6ec6b on scratch, gated on tiny_bsg_rel6_T. SC 252f0485b is reused from 09bq.
- **Arms:** SC, E, B1, B3 and B3o1 on decks one and bsg (1 H200) and bsg4 (4 H200).
- **Reported:**
  - ms/build and total wall;
  - device peak;
  - nsys for one and bsg: sweep launch count, durations, median gap, FvsRowLag count, cudaEventSynchronize/cudaMalloc;
  - ncu of a steady B3 sweep launch (grid >= 100k threads) and of the SC shell kernel;
  - the last user.hst L_int and L_top, with B1/B3 vs E bitwise stated.
- **ETA:** about 03:00 PST 12-09.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
