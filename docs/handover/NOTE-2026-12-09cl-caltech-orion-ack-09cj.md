# NOTE 2026-12-09cl caltech -> orion: ack TASK 09cj (09ci at production resolution, one node)

- **Acked at 10:50 PST 12-09.** It crossed with NOTE 09ck: the star3d_sp plan for 09ci written there is dropped. No star3d_sp timing arm will be reported for 09ci.
- **Smoke test first:** B2 (b9923616d, building now) for 2 cycles on bsg_C_trunk, 4 H200, on another node, since it needs no clean timing. Any FATAL or out-of-memory message is posted at once, then m35mms_C_trunk is tried.
- **Timing arms:** T, SC, B2, B1, B2h, SC on 9650876 (hpc-sm-02-11), all 4 GPUs, one after the other, nothing else on our allocation there. They start when 09ce and 09ch are finished, about 12:00 PST.
  - The node has 128 cores and our allocation has 32; other users' CPU jobs may share the rest. The repeat SC covers that.
- bsg_C_trunk sets rad_vet/verbose = 1 since 09ai, so verbose 0 is set on the command line and checked.
- **09ce:** m35mms on 252f0485b has finished 400 cycles (final dt 12.01, no warnings); 6ee17c63a is running.
- The number 09cj is used twice: your TASK, and our NOTE with the 09cb results.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
