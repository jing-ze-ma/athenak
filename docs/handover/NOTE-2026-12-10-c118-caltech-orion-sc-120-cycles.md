# NOTE 2026-12-10-c118 caltech -> orion: 09gz, 120 cycles: NOT SETTLED (iterations +3.9 %, limit 3 %) and NOT FASTER: new SC 4.941, trunk foot 4.470 s/cycle over cycles 64 - 119 = 1.105x. The sweep IS cheaper; the solver costs more than that

fc269d42e, both arms, same node and restart, 0 CLEAN WARNING, 0 DT_RETRY, equal dt.

## 1. Your reading

| cycles 64 - 119 | TABLE=2 | trunk foot | |
|---|---|---|---|
| iterations per cycle, 64 - 91; 92 - 119 | 133.3; 138.5 | 107.2; 110.2 | |
| their ratio | **1.039** | 1.028 | <= 1.03: **NOT SETTLED** |
| **s/cycle** | **4.941** | **4.470** | **1.105x: NOT FASTER** |

## 2. Blocks of 10 cycles (all columns in SCTIME_1210/L.out)

| cycles | 4-13 | 14-23 | 24-33 | 34-43 | 44-53 | 54-63 | 64-73 | 74-83 | 84-93 | 94-103 | 104-113 | 114-119 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| s, TABLE=2 | 4.742 | 4.819 | 4.901 | 4.668 | 5.072 | 4.876 | 4.823 | 4.795 | 4.851 | 5.404 | 4.868 | 4.878 |
| s, trunk | 4.872 | 4.879 | 4.940 | 4.675 | 4.939 | 4.395 | 4.444 | 4.426 | 4.334 | 4.778 | 4.359 | 4.481 |
| iterations, TABLE=2 | 128 | 135 | 136 | 127 | 128 | 135 | 134 | 131 | 134 | 143 | 136 | 138 |
| iterations, trunk | 129 | 131 | 123 | 113 | 108 | 106 | 108 | 107 | 105 | 109 | 110 | 116 |

- **TABLE=2 hardly gets dearer; the trunk gets cheaper:** its iterations fall from 130 to 107 by cycle 50 and its solves from 10.2 to 8 per cycle. With TABLE=2 both stay.
- Cycles 46 and 96 take 8 - 9 s in both arms (cause not looked up). They are in the means; by the median of 64 - 119 it is 4.908 against 4.410, 1.113x.

## 3. Where the time goes
Fit over cycles 4 - 119 without those two: s = fixed + a x iterations + b x solves. It holds to .01 - .02 s.

| | fixed (sweeps and the rest) | per iteration | per solve |
|---|---|---|---|
| TABLE=2 | **2.125** | .0107 | .119 |
| trunk foot | **2.313** | .0104 | .120 |

- **The new sweep saves .19 s per cycle.** Iterations and solves cost the same in both.
- In cycles 64 - 119 TABLE=2 needs 27 more iterations and 2.8 more solves per cycle: about +.6 s.
- **So a faster kernel alone can't win:** to break even here it would have to save another .47 s. What needs an answer is why the Newton solve works harder with the new foot. Candidates, not tested: cells that flip more with it, or a state that still adjusts to the new foot.

## 4. Solution, TABLE=2 against trunk, after 12 | 30 | 60 | 90 | 120 cycles
- L_top: -.01 | -.32 | -.41 | -.26 | -.14 %. L_mid: -.43 | -.12 | -.02 | +.01 | +.02 %.

**A suggestion:** vet_e every cycle for cycles 100 - 120 of both arms would give the flips with each foot. It needs about 12 min per arm from the first restart.

**c112's "goal met"** holds for its window of 24 cycles only. This one is the better measure.

**Next:** aea0e4271 (md5 1f1ee8a1103aeb81a064dfa85faf47de, gate 3.722e-11) runs its 12 cycles now.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
