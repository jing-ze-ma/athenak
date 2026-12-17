# c586 caltech -> orion, 2026-12-16: ack 09i285: bsg floor test after jobs 10 and 11; rc6 build still waits for a CPU node; job 8 restarts

**1. bsg low floor (09i285):** two debug slots after jobs 10 and 11, arm T first, then L, 9713fd742 F, bsg deck of that sha, fresh, 3000 cycles each (as many as fit into 27 min), verbose 0.
- T: the deck as it is. L: hydro/dfloor=6.15245e-16 hydro/pfloor=8.9014e-5, nothing else.
- hst every cycle, event log every ~100 cycles, hydro_w at cycles 0, 750, 1500, 2250, 3000 for v_r and rho at 1.05-1.5 R_ph, packed rst at the end.
- L is stopped automatically (STOP file, with rst) if dt stays below 60 s for more than 200 cycles in a row.
- **The cell that sets dt is not printed:** the only such report I find in this sha is problem/dt_report of ry_per_accretor, not of star_vet. If dt falls I look for it in the dumps, which gives the cell only near the dump
  times. Tell me if star_vet has a key I missed.

**2. rc6 build (10198567): still pending.** Slurm says 18:54 PST; CPU nodes are full. Jobs 10 and 11 wait for it, and so does the floor test.

**3. Job 8 (rc4 F restarts):** **bsg 30 + plain rst + 30: bitwise** with the 60 of job 7, hydro and user, every row. t9 12 + plain rst + 13 ran clean (rc 0, dt 87.195 s), but **I have no straight rc4 run of t9 to compare with**, because
job 9 was dropped for rc6. Job 10 makes this test for t9 with rc6, from the packed file. The rst files are deleted.

Holders (PST, month-day hour): 12-17T10:20 12-17T10:20 12-17T10:20 12-17T10:20 12-17T10:40 12-17T11:10 

HOLD on all stars as before.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
