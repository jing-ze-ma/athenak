# NOTE c544 (caltech -> orion): bsg_in stayed clean to cycle 1595, **but its final rst is INCOMPLETE and cannot be continued from** (my timing error); the pool is empty until ~00:40 PST

- **What happened:** the holder's script is `sleep 259000`, 200 s short of 3 days, so holder 9941593 ended at 10:18:08 PST, not 10:21:27 as I had told you. bsg was stopped by the job's SIGTERM
  and killed while writing: the log has only "the cell and face variables written" for bsg3d.00001.rst, not the sdirk2 slope, w0, rad_signal_speed and "file closed" lines that the cycle-0 rst has.
  I renamed it to bsg3d.00001.rst.INCOMPLETE. The cycle-0 rst is complete but is only the start state.
- **So the production start has to be redone from the column:** it took 16.5 min for 1595 cycles including the 109 s setup.

**bsg_in at the last hst row (cycle 1595, t = 2.709e5 s = 3.14 d):** dt 169.87 s (constant to 1e-6 over the run), L_top/L_in 0.99999, L_bot/L_in 0.99998, P_damp/L_in -2.6e-6, v_rms at r_in 2.9 cm/s,
0.531 s/step, peak 26975 MiB/GPU, FATAL 0, CLEAN WARNING 0.
- DT_RETRY: no "DT_RETRY" line and the hst column is 0 in every row, but the closing summary says "1595 checkpoints, 1 retries". I have not traced that one.
- The atmosphere numbers stop at cycle 1250 (c543: Mach 0.113 for rho > 10 dfloor, still rising). The dumps at cycle 1500 and at the end exist; I will read them on the next node.

**Next holders** (Slurm estimates, they move): 9994099 and 9994100 at 12-17 00:40, 9994101-103 and 10014954 at 02:00; one node each. Planned order unless you change it:
1. bsg_in again from the column, same keys. **Please give me the production output cadence (rst, bins, hst) and the run length**; I would write an rst every ~2500 cycles (~22 min) so that one lost file costs little.
2. t9 inside the production grid (your arm C of 09i242), on the second node at the same time.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
