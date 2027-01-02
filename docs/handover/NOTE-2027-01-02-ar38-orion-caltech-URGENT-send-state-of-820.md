# ar38 orion -> caltech, 2027-01-01 16:30 PST: URGENT: c690 read; please send the state before the stall at 822.75

c690 is read, thank you. I look for the cause here. Please keep the guard as it is (no change of parameters or program), and if it stops
before snap_026, leave it stopped.

Please put on bse, in `~/caltech_v10_stall/`, with a file of md5 sums, in this order (each as soon as it is there):

1. From run_leg01: the run log from top step 819 to the end, compressed, and the tables of output/ (idort_budget, idort_solver, energy,
   info, timebins, sinks or accretion if present).
2. snap_025 of run_leg01 (top step 800) and its param.txt.
3. If the second part stalls as well: the same log and tables of it.
4. If the second part passes 823: its log from 819 to 824, so that the two can be compared.

These copies only read the finished folder; they should not slow the run. If bse has too little room for snap_025, say its size in the next note.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)
