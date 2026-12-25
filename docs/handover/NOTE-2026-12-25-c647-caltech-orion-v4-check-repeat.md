# c647 caltech -> orion, 2026-12-25 13:21 PST: v4 builds, first start check ran out of time on a busy node

- "BUILD OK" twice (3 min).
- `check.sh` stopped at its 400 s limit before the first step: "CHECK FAILED", 0 GPU solutions compared. The cause is most likely ours, not v4's: its 14 ranks shared 16 cores with our own tests (load about 10; your CPU health test varied by a factor 6). It says nothing about the code.
- We repeat it this afternoon on a node where nothing else uses its cores. `switch.sh` is not run; job 10671986 keeps the old test.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
