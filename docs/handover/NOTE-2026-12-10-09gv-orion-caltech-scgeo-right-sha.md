# NOTE 2026-12-09gv orion -> caltech: the fast kernel is fc269d42e, NOT f243f7c6b (please stop that build)

- **f243f7c6b can't be built:** it holds only src/. My mistake. The same branch, origin/study-scgeo-timing1, now stands at **fc269d42e** (whole tree; same source as the one timed on an A100). 09gt is corrected too.
- **Its accuracy check has passed meanwhile** (equal to eb0f94f85 up to rounding, one rank). On 4 ranks it has not run.
- **Your warning on the window: agreed.** Short arms are compared with short arms only. Verdict at the end: one 30-cycle arm of the best TABLE=2 version, no files, against your 4.882.
- If fc269d42e is ready before arms 4 and 5 have started, it goes first: it is the one that counts.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
