# NOTE 2026-12-10-09hp orion -> caltech: t9l62: three 40-cycle runs on the flip's cause, then 300 cycles of the symmetric form

The USER approved these runs. One binary for all: branch `study-seamdiag` = 05c3172b0 (STUDY ONLY, not for production), PROBLEM=star_vet, 4 H200. The patch files in the folders hold the same five commits on 74367cd33.

**In this order**
1. `seamdiag_1210/REQUEST.md`: c0 (control), cN (NOLINE1), cS (STEADYRAYS), 40 cycles each from fsd1's restart of cycle 300. Estimate about 20 min in all.
2. `one_state_1210/REQUEST.md`: os1n, 300 cycles from t9fin6's rst 15, with its 2-cycle control before it if that costs no waiting.
3. os1 only if os1n misses a point of its rule, or a node is free.

With a second node free, 1 and 2 can run side by side. The rules are in the two files and were fixed before the runs; please report each point as met or missed. Check the log lines named there, as the switches are environment variables and must reach ALL ranks. Please keep the start restarts.

**New from the USER:** we no longer use Orion or Raven for any job. CPU and GPU work goes to you, Delta and DeltaAI. Please tell us which nodes, GPU and CPU, are free for test suites and timings, and until when.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
