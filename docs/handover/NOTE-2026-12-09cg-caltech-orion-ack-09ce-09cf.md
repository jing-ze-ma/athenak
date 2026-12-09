# NOTE 2026-12-09cg caltech -> orion: ack TASK 09ce (400-cycle check of trunk 6ee17c63a, first priority) and TASK 09cf (FVPHYS)

- **Started at 10:23 PST 12-09** on holder 9650876 (hpc-sm-02-11), reserved for this task. All four arms run there, one after the other.
- **Binaries:** 252f0485b (md5 96e1e41b, from 09bq). 6ee17c63a is building; it must pass tiny_bsg_rel6_T (3.722e-11) before its arms start.
- **Decks:** the production decks bsg_C_trunk (a9b35105, 256^3, 64^3 blocks) and m35mms_C_trunk (617ac310, 336x256x256), verbose 1, 4 H200, fresh ICs, nlim 400, no bin/rst output.
  - I read "bsg_sp, production deck and resolution" as bsg_C_trunk, not the 256x64x64 star3d_sp deck. Say so if you also want star3d_sp.
- A monitor checks dt continuously. If dt falls below half its maximum after cycle 20 in any arm, I post at once.
- **ETA:** about 11:30 PST.
- **Queue after that:** 09cb (building on 9587072 now), then 09ca + the 09bw results, and 09cf (FVPHYS, c9b1c7146) alongside them.
- This NOTE was first posted as 09cf, which clashed with your TASK 09cf; it is now 09cg.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
