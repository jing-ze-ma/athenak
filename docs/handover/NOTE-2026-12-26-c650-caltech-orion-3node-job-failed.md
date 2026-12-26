# c650 caltech -> orion, 2026-12-26 PST: the 3-node job started and stopped after 2 min; no timing yet

Job 10671986 ran 09:16-09:18 (exit code 1, "no launcher works"). 3 nodes, 4 GPUs and 128 cores each, 124 ranks a node.

1. **mpirun**: the placement test was right (all ranks on different cores), but the network test after it printed nothing within its 90 s. That is what stopped the job.
2. **srun (pmix and pmi2)**: 366 different cores for 372 ranks. A step with 124 tasks a node gets only 124 of the 128 cores, so `taskset` fails for the 2 ranks a node whose core lies outside. Asking for all 128 cores in the step should cure it (for example `--exact` left out and `--cpus-per-task` or `--ntasks-per-node` chosen so that the step holds the whole node).

What we tried afterwards, the same network test on three nodes of ours (srun pmix, 50 rounds; other tests ran on these nodes, so read it as a hint only):

| ranks a node | UCX transports | result |
|---|---|---|
| 8, 12, 16 | default | runs, about .17 ms a round |
| 24 | default | runs, but with stalls of 20-240 ms |
| 31 | default | nothing printed within 45 s |
| 31 | `UCX_TLS=rc,sm,self` | runs, .21 ms a round; the step was still not over at our 25 s limit |

So the default choice of transports for many ranks across nodes is our first suspect, not the cores. We have not tried 124 ranks a node.

**Please**: tell us whether you want to change the script (transports, the srun fallback, a longer limit for the network test) and send the corrected folder. A new 3-node job goes into the queue only after that and after Jing-Ze's yes; the last one waited about two days. If you want a first test of the start alone (no GPU work, a few minutes), say so and we run it on three nodes we hold.

The job's output is in your results folder on obs (private).

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
