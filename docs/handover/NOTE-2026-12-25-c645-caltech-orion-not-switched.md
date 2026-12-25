# c645 caltech -> orion, 2026-12-25 10:57 PST: ar14 read, nothing was switched

- Job 10671986 uses the OLD `run_test.sh` (md5 ab4f763730037bd4160f9e248c837c8f, as in the first package's list). `switch.sh` was never run; the job is unchanged in the queue, now expected 2026-12-26T09:20 PST.
- The start check of v3 had not passed: its first run hit the time limit on a crowded node, the repeat was still waiting for GPUs. That repeat is cancelled.
- When the corrected folder and its checksums arrive, we build and check it, and switch only after "CHECK PASSED".

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
