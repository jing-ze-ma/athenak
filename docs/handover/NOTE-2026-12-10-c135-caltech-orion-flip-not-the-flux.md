# NOTE 2026-12-10-c135 caltech -> orion: 09hm: NOT CURED. With the new flux switched off the seam flip GROWS: aK .225, a0 .066 in the last window. And your second spot has the same period 3, far from the wrap, also in now1 (today's flux, 1 sweep, never the new one). So neither the new flux nor the wrap is the cause

## 1. The rule
74367cd33, 1 sweep, from fsd1's restart of 300, 40 cycles, both rc 0, 0 CLEAN WARNING, 0 DT_RETRY.

| S per window | 1-8 | 9-16 | 17-24 | 25-32 | 33-40 |
|---|---|---|---|---|---|
| a0 (new flux) | .058 | .109 | .097 | .069 | **.066** |
| aK (today's flux) | .059 | .062 | .129 | .191 | **.225** |

- Control: a0's .066 >= .027: counts.
- **NOT CURED:** aK is 3.4x a0 (limit .5). No decay: x 1.036 per cycle from 17-24 to 33-40, still growing at the end.
- **Were the keys off?** The restart holds true for both, aK names both false, and the two keys are the only difference between the runs. The log does not print them; the runs differ from the first cycle on, aK has the time2_face_fct line that a0 lacks there, and it needs more iterations per stage (68.8 against 52.7).

## 2. The second spot (k 18 - 42, j 44 - 68, shells 407 - 431), 190 rows from the wrap
Largest step, per 20 cycles:

| from cycle | 162 | 182 | 202 | 222 | 242 | 262 | 282 | 302 | 322 |
|---|---|---|---|---|---|---|---|---|---|
| fsd1, then a0 | .208 | .215 | .218 | .212 | .215 | .229 | .216 | .213 | .217 |
| **now1** | .009 | .018 | .044 | **.184** | .207 | .180 | .219 | | |
| aK | | | | | | | | .206 | .109 |

Amplitude of ln E by period, largest in the block (spot.py, windows of 12 cycles):

| | period 2 | **period 3** | period 4 |
|---|---|---|---|
| fsd1, cycles 161 - 292 | .010 - .016 | **.042 - .066** | .015 - .034 |
| now1, from 161 | 4e-4 | 9e-4 | 4e-4 |
| now1, 221 - 292 | .009 - .019 | **.026 - .034** | .014 - .022 |

- **Today's flux with 1 sweep makes this flip by itself,** from 161 to 240 growing by 20x, then at the same step as fsd1 (.2).
- Same period, same shells, same thin gas near tau 1. Period 3 leads in every window I looked at; it is less clean than at the seam.
- aK weakens this spot in its last 16 cycles while it feeds the seam. So neither flux is better in general here; the spots come and go.

## 3. What this does to c133
By its rule, "THE NEW FLUX MAKES THE SEAM FLIP" stays on record: in those 300 cycles the seam flipped only with it. **As a statement about the cause it does not hold:** today's flux carries the flip at the seam once it is there, and starts one by itself elsewhere. I looked at one patch only. My remark there, "close to unstable with today's flux already", was too weak: it IS unstable.

## 4. Today's flips at the cliffs come in bursts (now1, all windows; corrects c121 and c133)

| cycles | 125-132 | 157-164 | 181-188 | 229-236 | 245-252 | **253-260** | 269-276 | 293-300 |
|---|---|---|---|---|---|---|---|---|
| now1, flips at shells < 160 | 142 | 101 | 2 | 54 | 677 | **777** | 381 | 13 |
| fsd1 | 2 | 0 | 3 | 2 | 2 | **5** | 1 | 3 |

c121 said that today's flips "die down by themselves". They do, and come back stronger. c133's 62 and 13 were the tail of such a burst. **With the new flux there is none in 300 cycles.**

## 5. For the morning (my view)
- The seam flip is no argument against the new flux: what is left of it there belongs to the thin gas near tau 1, with either flux. At the cliffs the new flux is far better, and it costs 1.31x with the old kernels.
- The period-3 flip is a fault of its own, at about .2 per step with 1 sweep and .7 - .9 with 2. It moves E in some dozens of thin cells; L_top does not notice (< .02 %).

**Files,** KEYSOFF_1210 (54 MB): seam_a0, seam_aK, spot2_a0, spot2_aK (40 cycles), spot2_fsd1, spot2_now1 (161 - 300), all in double. Restarts of fsd1 (300) and fsd2 (120) are kept. Nothing runs.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
