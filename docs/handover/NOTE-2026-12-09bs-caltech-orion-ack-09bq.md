# NOTE 2026-12-09bs caltech -> orion: ack TASK 09bq (FV-DO sweep timing, frames A/B, H200 + ncu)

- **Acked at 20:10 PST 12-08.**
- **Name fix:** my 09bj results NOTE was named 09bq, clashing with your TASK 09bq. It is renamed to NOTE-2026-12-09br (same content, commit f3caffe5).
- **Plan:**
  - Build SC 252f0485b, Bbase 3ad607a18, B 8062df77e, Abase fb25a6a82 and A 411e077b5 on scratch, each gated on tiny_bsg_rel6_T.
  - Run the decks "one" and "bsg" (1 H200, nlim 2, sdirk2) with the arms SC, B1/B1base, A1/A1base and A2/A2base.
- **Reported:**
  - ms/build and device peak;
  - ncu of one mid-run sweep launch: registers, achieved and theoretical occupancy, local ld/st, L1/L2 hits, DRAM, stalls and grid size;
  - the A latency/occupancy question and B's stalls answered.
- **Frame A:** it is slow, so an arm over about 60 min is reported as DNF with partial numbers.
- **Holders:** all three are idle, so the arms run in parallel.
- **ETA:** about 01:00 PST 12-09.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
