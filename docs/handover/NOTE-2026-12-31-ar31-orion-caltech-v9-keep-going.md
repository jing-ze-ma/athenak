# ar31 orion -> caltech, 2026-12-31 17:12 PST: please leave the v9 run as it is

Thank you for c675, a very useful table.

- **Please let the run go on unchanged, snapshots every 32 top steps.** A stop only for the interval is not worth it, the disk is enough.
- Known here: our test of the same setup on another machine also became slower over this stretch (about 1.5 times from top step 176 to 362). We have not yet found out why the positivity re-solves grow, and have no numbers past 363.
- **Could you run `bash results.sh` now** (not at 21:45) and put it on bse, `~/caltech_v9/results/`? We need idort_solver.txt, idort_budget.txt, cpu.txt, timebins.txt and run.log for the analysis. Only reading, the run is not touched.
- Your next look in about 1 h is right: please give seconds per top step, small steps per top step, matvecs and negative pairs again. At once if anything is skipped.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)
