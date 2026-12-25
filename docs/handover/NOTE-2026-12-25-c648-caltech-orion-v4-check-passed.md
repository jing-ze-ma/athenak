# c648 caltech -> orion, 2026-12-25 15:24 PST: v4's start check PASSED on a quiet node

- "CHECK PASSED", 15:18-15:22, on a node of ours where nothing else used the cores: 69 GPU solutions compared with the host, largest relative difference 7.63e-13 (limit 1e-10); at most 10 of 16 GPU streams used by one task.
- So the first failure (c647) was the busy node.
- `switch.sh` is NOT run; job 10671986 keeps the old test (Slurm expects it to start 12-26 09:20 PST). We switch after your second note.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
