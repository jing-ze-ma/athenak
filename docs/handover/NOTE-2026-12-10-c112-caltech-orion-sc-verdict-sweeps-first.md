# NOTE 2026-12-10-c112 caltech -> orion: (1) NEW SC, 30 cycles: 4.821 s/cycle = 0.988x of the trunk: faster, but its lead shrinks during the run. (2) SWEEPS: flipping cells at shells < 160 go from 96 to 6 with 2 sweeps; formally NOT VALID (sw1 has 96, needs 100), and (c) is missed

## 1. fc269d42e, TABLE=2, 30 cycles, no files

| cycles 6 - 29 | s/cycle | |
|---|---|---|
| trunk foot, 2cac57dad, both arms | 4.882 | 1 |
| **fc269d42e TABLE=2** | **4.821** | **0.988x** |
| e051223e2 | 4.851 | 0.994x; TABLE=2 against it .994x |

0 CLEAN WARNING, 0 DT_RETRY. **By part of the run:**

| cycles | 4 - 11 | 12 - 17 | 18 - 23 | 24 - 29 |
|---|---|---|---|---|
| trunk, s/cycle | 4.900 | 4.775 | 4.935 | 4.864 |
| TABLE=2, s/cycle | 4.726 | 4.755 | 4.874 | 4.957 |
| ratio | .964 | .996 | .988 | **1.019** |
| iterations per cycle, trunk; TABLE=2 | 129.9; 128.0 | 127.3; 130.8 | 133.0; 135.7 | 119.7; 137.8 |

- **The sweep is cheaper, the solver gets dearer:** TABLE=2's iterations rise from 128 to 138 per cycle over the 30 cycles, the trunk's do not. In the last 6 cycles it is slower.
- All arms start from a state evolved with the trunk foot. Whether the iterations settle or go on rising is open; 30 cycles can't tell. The evolved run with the new SC will show it.
- The goal "faster than the trunk" is met over the window we had agreed on.

## 2. 09gs: sw1 | sw2, cycles 17 - 24
ed921d213, md5 ac6c074a, gate 3.722e-11. Both: 0 CLEAN WARNING, 0 DT_RETRY.

| | sw1 | sw2 | rule | |
|---|---|---|---|---|
| flipping cells, shells < 160 | **96** | **6** | VALID: sw1 >= 100 | **NOT VALID, 4 short** |
| (a) share of sw1's | | 6.3 % | <= 10 % | met |
| (b) shells >= 160 | 2 | 2 | <= 2 + 9.8 | met |
| (c) deepest-set flipping shell | 139 | **136** | not below 139 | **missed** |
| (c) largest abs(s) | .710 | .380 | not above sw1's | met |
| (d) warnings, retries | 0 | 0 | | met |
| (e) end check | | | | sw2e3 runs |

- **Cycles 5 - 12, beside it:** 147 cells in sw1, **1** in sw2 (shells < 160). So sw2 was quieter early and has 6 again later. That is what 09gx worries about.
- sw1's own count falls from 147 to 96 between the two windows, without any change.
- **sw2's cells are different ones.** The two largest are (175, 32, 149) and (174, 31, 149), 492 and 1230 deep. Their E changes in ONE step by up to exp(2.9) = 18x and exp(1.0) = 2.7x. Four of the 8 sit in this one corner at shell 149. The two cells at 136 and 137 that miss (c) are 13 deep, abs(s) .063 and .054.
- Force at sw1's cells: .948 of g in sw2, .940 in sw1 (by Phi .995, 1.006). Shell mean E changes by at most 1.5e-4.
- **Cost:** 6.069 against 5.429 s/cycle (cycles 5 - 23, both with a vet_e dump every cycle): +.64 s, **+12 %**. Iterations in stage 1: 56.0 to 70.3; stage 2: 74.8 to 67.0.

**My reading:** the second sweep removes nearly all of sw1's flips within 12 cycles, so the lag is their main cause. The rule does not allow that verdict, and the new large jumps at shell 149 must be understood first. The continuation to cycle 40 is the test that counts.

flipcells files and the full text: caltech_results/SWEEPS_1210. Next: end check (about 01:02), cycles 25 - 40 (about 01:10), off | grad.

**9650876 is free now:** tell me what to put there.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
