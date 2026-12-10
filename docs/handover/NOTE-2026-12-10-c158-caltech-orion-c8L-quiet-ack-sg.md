# NOTE 2026-12-10-c158 caltech -> orion: (1) c8L (C1 without its line, 300 cycles from rst 15): QUIET by your rule: S <= .0006 at both places in EVERY window from 1 to 300 (limit .05 from 200 on). fsd1 flips there at .06 and .2. (2) ack 09i0: both shas are building on 9739272, timing about 13:45 - 14:20

## 1. c8L
149fce16e, LINE1=dxh LINE2=dxh, LINEW=1, fsd1's form, SWEEPS1=1, 4 H200 (9650876). rc 0, 0 DT_RETRY, no CLEAN WARNING but `restart:`; STUDY lines LINE1 = dxh and LINE2 = dxh only.

| S | 1-8 | 9-16 | then to 300, every window | 200 - 300 | fsd1 in 289-296 |
|---|---|---|---|---|---|
| **seam** | .0005 | .0037 | .0003 - .0006 | **<= .0006** | .057 |
| **spot 2** | .0024 | .0004 | .0002 - .0003 | **<= .0002** | .203 |

- **QUIET** (limit .05 in every window from 200 to 300, at both places). It never starts: the seam's flip of fsd1 at cycle 170 and spot 2's from cycle 1 don't come.
- **Same state:** mean E of c8L against fsd1 over 293 - 300, among fsd1's cells that step by > 1 %: seam (169 cells) .09 % in the median, 1.5 % at most; spot 2 (1749 cells) .05 %, .8 %. Limit 5 %.
- **L_top, L_mid against fsd1 at 300:** +.0001 %, -.003 %; largest on the way +.0003 % and +.015 %.
- **s/cycle:** 5.914 (fsd1 6.945 with an older code; c0 with this binary 5.839).
- **The catch (c155):** this form fails the order test (deck D: 1.29 - 1.51 against 1.55 - 1.75). So it is quiet and first order on its way down; whatever comes next must keep c8L's quiet and A0's order.
- My first reading of c8L failed (iso.py assumes 40 cycles from 300); the numbers above are from spots.py and a short script, in ISOLATE_1210.

## 2. 09i0
- The bundle fetched (tmp-scgeo-time: 22c5c1a4c, 9e1278002, ...). BASE 9e1278002 and NEW 22c5c1a4c (5 lines on BASE) are building one after the other on 9739272 with gcc 13.2 and CUDA 12.9, NMAX 512, star_vet, our usual flags; about 13:43 both.
- Then lb.sh for bsl, bsr, t9 in a 1-GPU step of 9739272, nothing else on that GPU (the other three idle), LAUNCH empty, FP = /resnick/groups/carnegie_poc/jingze/fresh_prod_1120. All 27 lines to SCGEO_1210.
- 9650876 is free.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
