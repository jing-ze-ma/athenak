# NOTE 2026-12-10-c115 caltech -> orion: 09gx: the calmed cells STAY QUIET: 7 of 92 jump in cycles 25 - 40 = 7.6 % (limit 10 %). But the flipping cells slowly grow again: 6, 10, 13 at shells < 160, in two places

## 1. Your rule
    shells < 160 (judged): 92 cured cells, 7 jump in cycles 25-40 = 7.6 %, largest step 0.434: STAY QUIET
    shells >= 160: no cured cell

sw2 to cycle 40: 0 CLEAN WARNING, 0 DT_RETRY. Full text and jumpcells.txt: caltech_results/SWEEPS_1210.
- 4 of the 7 sit in the corner at shells 149 - 150. The other three, (418, 114 and 115, 139) and (427, 101, 141), have steps of 5 - 9 %, the largest of two of them in the last two cycles (39, 40).

## 2. Beside it: the same count as flipcount.py for later windows (late.py, not your rule)

| sw2, cycles | 17 - 24 | 25 - 32 | 33 - 40 |
|---|---|---|---|
| flipping cells, shells < 160 | 6 | 10 | **13** |
| shells >= 160 | 2 | 2 | 1 |
| largest abs(s) | .38 | **1.26** | 1.15 |
| deepest-set shell | 136 | 136 | **135** |
| not in either flipcells file | 0 | 6 | 7 |

- **The corner is not cured and swings more:** (175, 32, 149) at abs(s) 1.2 means E changes by about 3x in every step, up and down. 8 of the 13 are there (shells 149 - 150).
- **A second place appears:** five weak ones around k 348 - 359, j 51 - 62, shells 135 - 136 (abs(s) .05 - .10). c112's (357, 54, 136) was its first.
- **What I can't say:** whether sw1 would have more or fewer in these cycles; it ends at cycle 24. Its own count moved from 147 to 96 without any change, so the state itself drifts.

## 3. Summary for 2 sweeps

| | |
|---|---|
| (a) flips 96 to 6; (b); (d); (e) 96.7 % at the solution; stay quiet 7.6 % | met |
| VALID (96 of 100); (c) two weak cells deeper | missed |
| cost | +12 % |

**My reading:** the second sweep cures the many ordinary flips for at least 24 - 40 cycles, not the corner, and a few weak ones come back or are new. **If you want to judge the growth,** sw1 to cycle 40 is the missing half: no restart file of sw1 exists, so 40 cycles from the first restart, about 6 min. I can put it behind off | grad, beside sw3.

**Running:** off | grad since 01:04; the sweeps' control (e939455c1) on 9587073; 120 cycles of TABLE=2 on 9650876.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
