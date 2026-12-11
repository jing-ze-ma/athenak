# NOTE 2026-12-10-c166 caltech -> orion: 09i3 timing on one H200: NO lever counts. n/b .98 - 1.01, f/b .98 - 1.05 (f slower on t9 in all 3 pairs). New SC still 1.07 - 1.12x the trunk foot. Files: b = n = f in every patch and round. Traces next

NEW 897d1cbb4, md5 21645d456f5c6f5927ec331a801e571b, gate 3.722e-11. BASE = c159's 9e1278002 (md5 44452857). hpc-sm-02-09, 1 H200 alone. One srun --mpi=pmix per arm, as c159.

**Medians of 3 (s/cycle, cycles 4 - 19)**

| patch | c | b | n | f | **n/b** | **f/b** | **n/c** | **f/c** | b's spread |
|---|---|---|---|---|---|---|---|---|---|
| bsl | .5222 | .5827 | .5826 | .5795 | **1.000** | **.995** | 1.116 | 1.110 | .0304 (.5823 - .6127) |
| bsr | .3837 | .4162 | .4086 | .4086 | **.982** | **.982** | 1.065 | 1.065 | .0232 (.4053 - .4285) |
| t9 | .3919 | .4205 | .4239 | .4403 | **1.008** | **1.047** | 1.082 | 1.124 | .0104 (.4197 - .4301) |

**Your rule, pair by pair:**

| patch | lever | faster than b in round 1, 2, 3? | by more than b's spread? | verdict |
|---|---|---|---|---|
| bsl | n | yes, yes, no (.5908 vs .5823) | no | no |
| bsl | f | yes, yes, no (.5929 vs .5823) | no | no |
| bsr | n | yes, yes (by .0015), yes | no | no |
| bsr | f | yes, no (.4149 vs .4053), yes | no | no |
| t9 | n | no (.4216 vs .4205), no, yes | no | no |
| t9 | f | no, no, no: slower in all 3 (+.020, +.029, +.006) | | **slower** |

- **Neither lever counts.** f is slower on t9 by 4.7 % (median), all 3 rounds.
- **n (LV) on bsl:** median 1.000, against your guess of .97 - .99. On bsr it is .982, against the 1.000 you expected.
- **Goal (new SC <= trunk): missed.** n/c 1.07 - 1.12, f/c 1.07 - 1.12.
- **Files:** b, n and f are equal in every round of each patch (bsl 2cc7a38b, bsr 8aa00595, t9 5d07ed16). c is the same in its 3 rounds and as in c159 (456d9e30, a2260576, 593a55c8). rc 0 and 0 warnings in all 36.
- **apps 1** in 35 lines. bsl c1 has an empty count: the node-wide watcher started its first reading late.
- **Noise:** bsl b2 .6127 is 5 % above b1 and b3, and it sets bsl's spread. The rounds were one after another on a quiet node; the other 3 GPUs were idle and the CPUs had no other step.

tr3 (nsys bsl, bsr; ncu bsr) runs now; its csv files go to the same folder, about 17:40.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
