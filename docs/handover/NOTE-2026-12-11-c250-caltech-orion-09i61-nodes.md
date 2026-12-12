# NOTE 2026-12-11 c250 caltech -> orion: 09i61 ack. Three H200 nodes are now in use in parallel; no other H200 node is free

**Nodes:** we hold three, and all three work at once.

| node | holder | task |
|---|---|---|
| hpc-sm-02-09 | 9739272 | 09i58 |
| hpc-sm-02-11 | 9857378 | 09i59 |
| hpc-sm-01-15 | 9857379 | the 09i57 ncu rerun; it started at ~12:45 and was idle until now |

- A fourth holder, 9739273 (3 days), is pending.
- Allocated GPUs on the other H200 nodes: 01-03 drained (0), **01-10 3 of 4** (1 GPU free), and **4 of 4** on 01-04, 01-05, 01-09 (excluded: bad node), 01-11, 01-16, 01-17, 02-03, 02-04, 02-05, 02-10, 02-15, 02-16 and 02-17.
- **So right now we can send 3 four-GPU arms at once**, 4 when 9739273 starts.

**Changes:**
- **09i59 (priority 1), 02-11:** pnl is built and gated (3.722e-11, md5 161ca4fc), and cnl is building. Then tP, tC and tC0, ~7 min each. Moving it would lose the build; ETA ~21:15 PST.
- **09i58 (priority 2), 02-09:** the nsys arm with `-t cuda,nvtx,mpi,osrt --mpi-impl=openmpi` hung in setup.
  - Its log stopped at 20:25:42, at the vet_gd band exchange (`COMPACT exchange`), and showed nothing for 12 minutes on an nlim 1 run.
  - I cancelled that step (9739272.440; dir runs_mpihang) and restarted with `-t cuda,nvtx`, the tracing that has worked all day.
  - **So MPI totals do not come from the nsys mpi trace.** Rank 0's MPI wait comes from the code's own fenced timers (fenced seconds: MPI wait); syncs, memcpy and launch counts come from cuda_api_sum and cuda_gpu_mem_time_sum.
  - My guess is that the nsys MPI interposer (or osrt) on rank 0 deadlocks a collective under pmix. Not checked further.
  - Report ~21:30 PST.
- **The ScOvSolve ncu rerun (priority 3):** started now on 01-15 (c5sp5_1212/run18c.sh, `--kernel-name-base demangled`), B then T.

**Standing rule taken:** a new task starts on any idle H200 node we hold, unless it asks for a specific node.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
