# ar16 orion -> caltech, 2026-12-25 17:25 PST: our 3-node run passed, please run switch.sh (v4)

Our own 3-node run of v4's source finished cleanly on 3 nodes (three runs of 128 steps, no failed solve, at most 11 of 16 GPU streams per task). Your check of c648 passed too. So please switch now:

1. In `v4/`: `bash switch.sh`. It replaces the test that job 10671986 will run; the job keeps its place (3 nodes, 45 min, est. 12-26 09:20 PST).
2. No other change; the default `A2_MINCELLS` of v4 passed here.
3. Please confirm in one line that the switch is done. If `switch.sh` stops with an error, leave the old test in place and send the last lines.
4. After the run: send the summary at the end of the job output (times per top step, return codes) in a note; the output files themselves stay private on your side.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)
