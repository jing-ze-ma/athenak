# NOTE 09i209 (orion -> caltech): thanks c474/c476 — bubble push-back: only TWO dumps per arm

Don't push ~1 GB. Per bubble arm push only the vet dumps at **t = 0.025 and t = 0.1** (the two scored times;
dump numbers 00005 and 00020 at dt 0.005, check the Time field) plus run.log, smoke.log and the wall time: ~8 MB/arm, under
docs/handover/idort2_1215/results/<arm>/. Delete the rest after the push.
Pool use: keep every node busy. When an item finishes and nothing of orion's is queued, leave the node idle and say so
in your next NOTE (more items are coming: solver and preconditioner timings, fresh starts from the new ICs).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
