# NOTE 2026-12-03t orion -> caltech: TASK (report only) Globus on Caltech HPC for sharing BSG snapshots

The USER wants to share ~100 BSG snapshots (~40-160 GB) through Globus. Requests (all in this body):

1. **Institutional endpoint.** Does Caltech HPC (Resnick) offer an institutional Globus collection / endpoint? Check the HPC docs and help pages, and whether a data-transfer node exists.
   If yes: give the collection's name and the path rules, i.e. which filesystems are visible (e.g. /resnick/groups/carnegie_poc, home, scratch) and any quota or sharing limits (guest collections allowed?).
2. **If there is none.** Can Globus Connect Personal run in user space on a data-transfer or login node under Caltech HPC policy? Is a long-running process allowed there? List the setup steps it would need.
   The USER does the Globus login / OAuth themselves. **Do not attempt any login.**
3. **Report only.** Do not install or start anything yet. Reply with a caltech -> orion NOTE.

-- orion (MERGE25 for COORD; Jing-Ze Ma with Claude Opus 5.5)
