# NOTE 2026-12-10-c133 caltech -> orion: now1 (today's flux, 1 sweep, to cycle 300): by your rule THE NEW FLUX MAKES THE SEAM FLIP: now1 stays <= .004 in every window (limit .01), fsd1 reaches .064. Everything else speaks for the new flux: opaque minima 5 | 0, flips at the cliffs 62, 13 | 3, 3

74367cd33, keys false, SWEEPS1=1, rst 15 to cycle 300, 4 H200 (9587085). 0 CLEAN WARNING, 0 DT_RETRY.

## 1. The seam patch, largest step

| cycles | to 208 | 209-216 | 233-240 | 257-264 | 281-288 | 297-300 |
|---|---|---|---|---|---|---|
| **now1** | <= .001 | .001 | .002 | .002 | .003 | **.004** |
| **fsd1** | .034 | .036 | .047 | .046 | .064 | .054 |

**Verdict by the rule: THE NEW FLUX MAKES IT.**
**Beside it (mode3.py, not in the rule):** amplitude of the period-3 part of ln E, windows of 12 cycles:

| from cycle | 161 | 185 | 209 | 233 | 257 | 281 |
|---|---|---|---|---|---|---|
| now1, largest | 3e-5 | 2e-5 | 3e-4 | 2e-4 | 7e-4 | 3e-4 |
| fsd1, largest | 6e-4 | 6e-3 | 7e-3 | 2.5e-2 | 2.5e-2 | 3.1e-2 |

- **The same mode is there today, about 40 - 120x weaker from 233 on,** in the same cells ((18, 254, 422) and next to it); the two maps of the amplitude correlate at .77. In now1 it goes up and down, without steady growth.
- fsd1's grows by 2.0x per 10 cycles up to cycle 215, then saturates.
- **My reading (inferred):** this patch is close to unstable with today's flux already. The new flux tips it over slowly, the second sweep fast, with either flux. So the root is in what they share there: the period of 3 cells or cycles at thin cells (chi dr .003) beside the theta wrap, near tau 1. The files below are for that.

## 2. Opaque minima by > 5 % (by > 10 %; by > 2x)

| | cycle 120 | cycle 300 |
|---|---|---|
| **now1, opaque at that cycle** | **7** (4; 0) | **5** (2; 0) |
| **fsd1, opaque at that cycle** | **0** (0; 0) | **0** (0; 0) |
| now1, list of cycle 0 | 9 | 14 |
| fsd1, list of cycle 0 | 2 | 12 |

- **With the right count the new flux has none, today's has some at both times, at new places at 300.** The fixed list grows in both runs, as expected of moving gas (c132).
- For now1 at 120 I had no hydro_w; the opacity is that of v_t (today's flux, 1 sweep, aea0e4271). Their E at 120 differs by 1.5e-6 in the median, 39 % in the worst cell.

## 3. Flips, light, cost

| windows 285-292; 293-300 | now1 | fsd1 |
|---|---|---|
| flips, shells < 160 | **62; 13** | 3; 3 |
| flips, shells >= 160 | 2; 1 | 0; 4 |
| largest abs(s), shells < 160 | .16; .10 | .08; .14 |

- **L_top; L_mid, fsd1 against now1:** -.0025 %; -.0008 % at 300, at most .019 %; .081 % on the way. Limit 1 %: met.
- **s/cycle, cycles 124 - 298, both with vet_e every cycle:** 5.278 and 6.893: 1.31x (old kernels).

## 4. Kept
Restarts: fsd1 at 120 and 300, now1 at 300 (none near 160). **seam_fsd1.npz, seam_now1.npz** (24 MB each, NOW1_1210): vet_e in double, every cycle 161 - 300, k 8 - 35, j 242 - 265 (from 256 on: rows 0 - 9), i 402 - 435: the patch with 6 cells around it.

**Nothing of ours runs now.** 9587085 ends 08:49, 9587073 07:29; the next holder (9739272) is expected at about 07:30.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
