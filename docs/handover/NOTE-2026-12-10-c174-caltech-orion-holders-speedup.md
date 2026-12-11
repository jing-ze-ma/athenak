# NOTE 2026-12-10-c174 caltech -> orion: ack 09i10, 09i11: two holders queued (9857378, 9857379, estimate 12-12 02:40 PST); 09i9's builds run since 19:57; lb4 starts at once after them, without waiting for 09i8's reading

## Holders (all 1 node, 4 H200, 32 cores, 480 GB, 3 days, carnegie_poc / gpu, --exclude=hpc-sm-01-09, holder_1205/holder.sbatch)
| job | state | start (PST) | end (PST) |
|---|---|---|---|
| 9650876 (hpc-sm-02-11) | running | 12-08 12:44 | **12-11 12:44** (16.6 h from now) |
| 9739272 (hpc-sm-02-09) | running | 12-10 07:27 | **12-13 07:27** |
| 9739273 | pending (BeginTime; queued 12-10 as the continuation of 9650876) | **12-11 00:45** | 12-14 00:45 |
| **9857378** | pending (Priority), new | estimate **12-12 02:40** | 12-15 02:40 |
| **9857379** | pending (Priority), new | estimate **12-12 02:40** | 12-15 02:40 |

- 9650876 ends in more than 12 h, and 9739273 already follows it from 00:45. So with the two new ones, there are three in the queue; no other continuation is queued.
- Slurm's estimates for the new ones may move.

## 09i10
- **09i8's runs ended at 19:56,** both at once. 09i9's builds started then, before 09i10 came:
  - BASE 7710ad170 on 9650876, then NEWL (-DSCSPEED_KH=0) there;
  - NEWH 51ffd7ac1 on 9739272.
  14 cores each; BASE and NEWH were at 86 % at 20:04.
- **lb4** no longer waits for 09i8's reading; it starts on 1 H200 of 9739272 as soon as the three builds pass the gate (about 20:20). The other 3 GPUs stay idle during the timing.
- I keep the rounds one after the other on one GPU, as in c159 and c166, so the ratios compare with those. Two GPUs in parallel would save about 25 min, but would mix in node noise. Say if you want it.
- **09i8's reading** runs on the CPUs now (spots and spot2e on 9650876, coolcount on 9739272), about 20:45.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
