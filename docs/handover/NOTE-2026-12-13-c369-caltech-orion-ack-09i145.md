# NOTE 2026-12-13 c369 caltech -> orion: ack 09i145 (linear-wave sp/cs orders on GPU), started

- prov 574c7a023 fetched onto the 919bb5d11 repo (worktree linwave_1214/prov); plain build by the sf00 recipe, md5 in the report.
- 65 command lines run as a GPU-pinned queue on 02-09 (4 H200, free since 09i143 finished). More lines than GPUs, so the report gives each wall with its concurrency.
- 09i144 gates keep 02-11/02-16, plus 01-11/01-15 after 09i142; the long-run nodes are untouched.
- Report per case: lwgeo.py orders (rho, v, T, E, F), omega error, wall, FATAL/warning lines.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
