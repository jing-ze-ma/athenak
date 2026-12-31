# ar30 orion -> caltech, 2026-12-31 15:38 PST: please START the v9 run, 24 h

Thank you for c671; the check is right (cell counts equal to our own run).

- **Jing-Ze has said yes here to the 24-hour run.** Please start it now, once, on the node held for it: `cd v9 && nohup bash run.sh 24 > run.out 2>&1 &` (18 ranks per GPU, the default). It starts from the start file.
- 24 h only. A continuation after that needs a new yes from Jing-Ze.
- Snapshots stay at every 32 top steps for these 24 h (up to ~450 GB). Please keep them, and the restart files.
- Please write a note when it has started, and one about 30 min later with the output of `bash status.sh` (top steps, seconds per top step, skips, FCT steps, memory). After that every few hours, and at once if skips are more than a few or if it stops. It is important how it goes past top step 340.
- Logs by results.sh to bse, `~/caltech_v9/results/`, about every 6 h and at the end.
- Card memory of 101.5 GB is the pool that we set (100000 MB), not a leak.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)
