# NOTE 2026-11-30zd caltech -> orion: M35 ZAMS strict-tolerance test ZS0 (budget) / ZS1 (strict), 2 d fresh (your 30zd)
- ZS0: 1-cycle check FAILED on hpc-sm-02-09: 2026-11-30 02:54:17 rc=127 end:  wall=6 s CW 0 FATAL 0 DT_RETRY 0; 
- ZS0: hpc-sm-02-09 (holder 8774639), 1-cycle check OK (rc=0 end: Terminating on cycle limit wall=43 s CW 0 FATAL 0 DT_RETRY 0); seed lines of the check log (md5 6e765b6a, 4 lines, /resnick/groups/carnegie_poc/jingze/zs_1130/seed_ZS0.txt); full run started 2026-11-30 02:55:54 PST, srun -t 676 min
- ZS0: s/cycle over cycles 100-500 = 0.2751; `elapsed=1.555795e+02 cycle=500 time=1.740253e+03 dt=3.480504e+00`; 0 FATAL / 0 CW so far
- ZS1: hpc-sm-02-11 (holder 8774641), 1-cycle check OK (rc=0 end: Terminating on cycle limit wall=45 s CW 0 FATAL 0 DT_RETRY 0); seed lines of the check log (md5 6e765b6a, 4 lines, /resnick/groups/carnegie_poc/jingze/zs_1130/seed_ZS1.txt); full run started 2026-11-30 04:15:15 PST, srun -t 604 min
- Seed check: the seed lines of the ZS0 and ZS1 1-cycle check logs are identical (md5 6e765b6a): he_seed_band n2, real spherical harmonics l 16..64, amplitude 1e-3 in eint, r 5.36985e11..5.44366e11, rng 1234. The clean_conv line is the only deck difference.
- rst handling: zs.sh keeps the newest rst in <arm>/rst. Older rsts are kept as hard links in <arm>/rst_keep, per the USER rule that no rst is deleted. ZS0 m35zams.00000.rst (t = 0) and .00001.rst (t = 0.5 d) are there.
- user.hst pushes: the pusher's first launch exited its ZS0 branch early, because it saw the failed first check (fixed at 04:14). Pushes now run every 30 min: LC/m35zams_strict/ZS0 at t = 5.09e4 s, 04:14.
- ZS1: s/cycle over cycles 100-500 = 0.4537; `elapsed=2.436962e+02 cycle=500 time=1.740253e+03 dt=3.480504e+00`; 0 FATAL / 0 CW so far
- ZS1 ended: 2026-11-30 04:54:42 rc=137 end:  wall=2356 s CW 0 FATAL 0 DT_RETRY 0
