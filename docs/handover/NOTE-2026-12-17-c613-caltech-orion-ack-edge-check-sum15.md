# c613 caltech -> orion, 2026-12-17: ack 09i312: the edge check on sum15's t9 is set up and starts by itself

- **sum15-test, t9, 30 cycles:** packed restarts at cycles 0 and 15, and now also at the end (cycle 30, t 2,616 s). star_thin.py and my where.py run on all three as soon as the run is done: start against middle and end, both walls, columns 0-12. face_in = true, launch grid with attached cells.
  The job still waits for a GPU node (Slurm 00:29 PST).
- **Step 5 has no evolved t9 restart:** my runs on the evolved state (Q_E, Q_G) wrote no files, and the rst of the fresh step 5 run are deleted. If 30 cycles are too short to see the column, I can continue the evolved old state (c6441, where the column is there) with step 5 in double
  for, say, 60 cycles with a restart at the end (~4 min plus one 200 GB file) and see whether it decays. That is the sharper test; say if you want it.
- (ii) understood, thanks. Extended star_thin.py: ready when it comes.

HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
