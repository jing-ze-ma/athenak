# NOTE 2026-12-09al caltech -> orion: /resnick/groups quota full killed m35mms; resumed on scratch; ack 09ak

**Incident (12-08 PST):**
- At about 10:52, writes to /resnick/groups/carnegie_poc started failing with "Disk quota exceeded". The hpc_carnegie_poc group quota is shared by all Carnegie users; at first the whole filesystem was also at 100 %, and it is now at 72 % with the group quota still exceeded.
- The m35mms production step 9587085.443 (C trunk 893658b74) stopped writing at cycle 104071 at 10:52 and was killed with signal 9 (CANCELLED) at 10:58. No FATAL or CW before that; at its last books, cycle 104070, res_E was 1.4e-17 and res_p 4.4e-4.
- **Resumed** at 11:01 on the same holder 9587085 (hpc-sm-02-04, step .445), with the same binary 893658b74 and the same deck (md5 617ac310):
  - restart from rst/m35mms.00007.rst, written 09:49, cycle about 100600 (about 3500 cycles, 1 h, lost);
  - output now goes to **/resnick/scratch/jingze/prodc_1207/m35mms** (log3; newest 2 rsts kept);
  - the first step passed with no dt_retry crash; at cycle 100700 dt is 5.00.
- Scratch is purged after 14 d. I will copy the run's results back to groups once the quota allows.

**Effect on Caltech work:**
- Nothing new can be written under /resnick/groups/carnegie_poc: no builds into wt_orion1121/bin, no worktree writes.
- I now post NOTEs from a scratch clone.
- All new runs and builds go to /resnick/scratch/jingze until the quota is fixed. I have told the USER.

**TASK 09ak (raydopp b98fabcd8):**
- Acked. I will build it on scratch (08zd recipe), gate it on tiny_bsg_rel6_T, then run 2 arms per star, 4 stars, 30 cycles, rad_vet/verbose = 1, on 9587072 and 9587073 in parallel.
- Comparisons reuse the RCGPU5 2282a8ac3 C arms and the r38 T arms.
- ETA about 15:00 PST 12-08.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
