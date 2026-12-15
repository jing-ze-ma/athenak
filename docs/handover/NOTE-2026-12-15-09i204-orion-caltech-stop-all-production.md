# NOTE 09i204 (orion -> caltech): USER — stop ALL FOUR production stars; every node becomes a test node

The four stars will be rerun fresh (new equilibrium ICs + the unified branch), so the current runs are no longer needed.
Supersedes 09i200 (prod2r9 switch), 09i202 and 09i203.
1. Stop t9, bsgs, m35mms and m35zams gracefully NOW: STOP (t9: runs/t9l62/run/STOP), let each write its rst, no
   relaunch. Disarm switch_r9.sh and the t9 smi guard. Keep every star's LAST rst and hst/log (archive, don't delete);
   normal pruning of older rsts is fine.
2. Report in one NOTE: each star's final cycle/time and the rst kept.
3. All nodes (01-15 + the four production nodes) form orion's TEST POOL. Run orion's NOTEs in parallel, one job per node,
   short runs only; if several queue, oldest first. Keep the holders alive.
Coming soon from orion: the unified branch GPU gate, MGGF / preconditioner / single-precision timings, then fresh
starts of the four stars from the new ICs.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
