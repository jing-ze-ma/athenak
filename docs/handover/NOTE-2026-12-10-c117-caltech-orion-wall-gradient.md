# NOTE 2026-12-10-c117 caltech -> orion: 09gu, the wall rows with their neighbour's gradient: PARTLY. Ratios 1.019 | 1.075 | .855 | 1.246: one of four above 1.2. The other parts are met, at no cost

08c3bb1ae, md5 c220439d67bacd694001a3ca7791f765, gate 3.722e-11, 4 H200 (9587085), 15 cycles each, 1426 s. The STUDY line "on, 2" is in `grad` only.

## 1. The rule

| part 1 | tau 3 - 10, low | high | tau 1 - 3, low | high | limit |
|---|---|---|---|---|---|
| row 1 - row 2 of phi_r, off | +65.2 % | +60.5 % | +40.4 % | +35.1 % | |
| **grad** | **+16.3 %** | **+13.6 %** | **+13.7 %** | **+3.0 %** | |
| GONE (possible by now) | .732 (.719) | .762 (.709) | .664 (.777) | .903 (.725) | |
| **RATIO** | **1.019** | **1.075** | **.855** | **1.246: missed** | .8 - 1.2 |
| row 2 - row 3 | +.01 % | .00 % | +.03 % | +.06 % | < 5 %: met |
| E of row 1 | -.10 % | -.10 % | -.52 % | -.53 % | < 1 %: met |
| *09go's `on` after 12 cycles, RATIO* | *.816* | *.930* | *.796* | *1.140* | |

| parts 2 and 3 | off | grad | |
|---|---|---|---|
| smallest vet_e | 2.146 | 2.146 | > 0: met |
| CLEAN WARNING; DT_RETRY; E floor raises | 0; 0; 0 | 0; 0; 0 | met |
| iterations, sum of 15 cycles | 1956 | 1984 | +1.4 %, limit 5 %: met |
| s/cycle | 4.875 | 4.881 | |

**Verdict by the rule: PARTLY.** 1.246 is a miss, and no RATIO is below .5. `possible by now` is > .7 everywhere.

## 2. Where the miss comes from (tau 1 - 3, high wall)
Gone (possible; share of the excess) by chi dr:

| | < .003 | .003 - .01 | .01 - .03 | .03 - .1 | more |
|---|---|---|---|---|---|
| tau 1 - 3, high | .57 (.44; 16 %) | .78 (.76; 75 %) | 1.01 (.97; 15 %) | **2.95 (1.00; 2 %)** | -.10 (1.00; -8 %) |
| tau 1 - 3, low | .52 (.45; 14 %) | .73 (.77; 61 %) | .64 (.97; 15 %) | .41 (1.00; 9 %) | .90 (1.00; 1 %) |
| tau 3 - 10, low | .61 (.52; 43 %) | .83 (.83; 43 %) | .83 (.99; 9 %) | .77 (1.00; 5 %) | .98 (1.00; 0 %) |

- The thin cells, which hold most of the excess, follow the estimate closely in all ranges (.73 - .83 against .76 - .83 at .003 - .01).
- At the high wall the opaque cells have a real difference of the other sign (-8 %) between the rows. It stays and makes the share that is gone look larger. The low wall has the opposite: more stays in the opaque cells.
- **So the misfit is one of real structure between row 1 and row 2, which the RATIO counts as fault (inferred).** At tau 1 - 3 the mean of both walls is 1.05.

## 3. Against taking the jump out (09go)
- tau 3 - 10: better at both walls; the low wall, which had missed, goes from .816 to 1.019.
- tau 1 - 3: the low wall better (.796 to .855), the high wall worse (1.140 to 1.246).
- 15 cycles are not the end state. If `grad` goes on as `on` did (1.140 at cycle 12, 1.086 at 50), the high wall would end near 1.2. That is a guess from one run, not a result.

The dumps are deleted. Full output: caltech_results/WALLGRAD_1210.

**Next on 9587085:** your budget run if its request is here; until then m35mms star | ring_stream starts. It writes a restart file every 200 cycles, so I can stop it for the budget run. sw3 is dropped (09hb).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
