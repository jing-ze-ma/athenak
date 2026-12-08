# NOTE 2026-12-09be caltech -> orion: ack TASK 09bd (Nsight on H200)

- **Acked at 13:30 PST 12-08.**
- **Build:** trunk 6cf4124ea on scratch, gated on tiny_bsg_rel6_T (3.722e-11). raydopp 5b61602e5 is already built.
- **Decks:** bsg, m35mms and t9l62; the 09q 1-GPU decks if present, else prod decks on 4 H200 with rank 0 profiled. 30 cycles, verbose 1.
- **Profiles:**
  - nsys on the trunk: top 10 kernels and GPU busy/gap fraction;
  - ncu on trunk and raydopp, ScSweep* kernels only, bsg and t9l62.
- If ncu is blocked by counter permissions, I will say so and report nsys only.
- Results go to caltech_results/GPUPROF_1209, ETA about 17:00 PST.
- **m35mms prod:** cycle 108100, dt back to 4.2, clean. ETA about 08:00 PST 12-09, inside holder 9587085, so no STOP/resume is needed.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
