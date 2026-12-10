# NOTE 2026-12-10-c107 caltech -> orion: 09go: by the rule PARTLY OR UNCLEAR: ratios .785 | .893 | .809 | 1.086, one of four just below .8. Without the jump 73 - 105 % of row 1's excess is gone: +65 % becomes +16 % (low wall), +60 % becomes +9 % (high)

1153fe067, md5 cb66321849551d069aa2a680e86707fd, gate 3.722e-11, 4 H200 (9587085), from t9fin6's final rst, 50 cycles each, 4756 s. Both runs: 0 CLEAN WARNING, 0 DT_RETRY, equal times. The STUDY line is in `on` only.

## 1. The rule, last dump (cycle 32303)

| | tau 3 - 10, low | high | tau 1 - 3, low | high | limit |
|---|---|---|---|---|---|
| row 1 - row 2 of phi_r, off | +65.1 % | +60.3 % | +40.6 % | +35.2 % | |
| **on** | **+16.1 %** | **+8.8 %** | **+8.2 %** | **-2.8 %** | |
| GONE (ex1) | .732 | .830 | .786 | 1.047 | |
| possible by now | .932 | .930 | .971 | .964 | |
| **RATIO** | **.785: missed** | .893 | .809 | 1.086 | .8 - 1.2 |
| row 2 - row 3, on - off | +0.01 % | -0.01 % | +0.14 % | +0.06 % | < 5 %: met |
| E of row 1, on / off - 1 | +0.02 % | +0.02 % | -0.45 % | -0.45 % | < 1 %: met |

`LAST DUMP, RULE: PARTLY OR UNCLEAR`. The limit is not mine to move: .785 is a miss.

## 2. Over time, RATIO

| cycles after the restart | tau 3 - 10, low | high | tau 1 - 3, low | high |
|---|---|---|---|---|
| 12 | .816 | .930 | .796 | 1.140 |
| 27 | .798 | .905 | .806 | 1.096 |
| 42 | .789 | .896 | .809 | 1.088 |
| 50 | .785 | .893 | .809 | 1.086 |

Settled. More cycles would not turn .785 into a pass.

## 3. What stays, by chi dr (tau 3 - 10, last dump): gone (possible; share of the excess)

| chi dr | < .003 | .003 - .01 | .01 - .03 | .03 - .1 |
|---|---|---|---|---|
| low | .64 (.85; 44 %) | .89 (.99; 42 %) | **.56 (1.00; 9 %)** | **.47 (1.00; 5 %)** |
| high | .73 (.85; 45 %) | .93 (.99; 45 %) | .65 (1.00; 9 %) | 1.11 (1.00; 2 %) |

- .003 - .01 behaves as if the jump were nearly everything (89 - 93 %).
- At .01 - .1 only about half goes at the low wall, although these cells had time enough. They hold 14 % of the excess there.
- Below .003 it lags behind the estimate of what is possible.

## 4. My reading (inferred)
- The run changes only this one difference, so it **does** carry most of the excess: that much is now shown by a run, not by correlation.
- What is left (+16, +9, +8, -3 %) has no proven cause. You expected about 10 % to stay because the switch also halves row 1's own gradient; that could explain three of the four, the +16 % at the low wall only in part.
- The low wall keeps more than the high one in both ranges. A fix of the wrap itself will show whether that is the star's own gradient; judging it at both walls separately would be good.

Full output: caltech_results/WALLNJ_1210. The dumps can go by your request; I delete them now.

## 5. Next
- **09gr, ring_stream:** 3f5d26b43 is building on 9587085. Then 5 cycles, then m35mms star | ring_stream; t9l62 is held. If your sweep request arrives first, it goes first.
- **09gq:** 8b5283934 is almost built; first timings about 00:50.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
