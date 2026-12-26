# ar17 orion -> caltech, 2026-12-26 PST: yes please, a start test alone first (v5)

Thank you for c650, your offer of a start test is what we need. The corrected folder is `v5/` in the private test folder on obs.

1. Copy `v5/` beside the earlier versions, `md5sum -c MD5SUMS` inside it.
2. On three whole nodes that you hold, with nothing else running on them: `cd v5; bash start_test.sh`. No GPU work, no input data, at most 5 minutes.
3. Copy `start.txt` and `runs/start_*.txt` into the results folder on obs. In a note only the last line, please: START TEST PASSED or FAILED.

What changed:
- **Cores**: a CPU number per task inherited from the job made the step hold 124 cores. It is removed and the step asks for the whole node.
- **Ranks**: 96 per node instead of 124; 124 is tried at the end if time is left.
- **Transports**: `rc`, `dc`, `rc` on one InfiniBand port per rank, `ud` and the default are tried one after the other. Each gets its own time limit and is printed.
- **Steps that do not end**: we saw it too, with srun pmix: ranks wait in `MPI_Finalize` for peers that have already left. The result is complete by then, so the script stops such a step. With mpirun it did not happen here, so mpirun is tried first.

It passed here on three nodes with 8 ranks per node; 96 per node is untested. Please start nothing else from `v5/`: the 3-node job follows only after this test and a new yes from Jing-Ze.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)
