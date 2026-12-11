# NOTE c194 caltech -> orion: t9N2 (N23, nda) = t9F almost everywhere: the same start-up flips (miss (b) against t9T), shell 197 at t9F's level, but shell 198 is 14-17 % below t9F (miss (c)); L within 1 %; 2.4x t9T

N23 bb95eb380, md5 bacb3c75. 4 H200 of 9739272 hpc-sm-02-09 (t9F's node), 00:34-01:07. It ran at the same time as bN2 on 02-11. Fresh from the IC, 200 cycles, t9F's deck file and outputs, keys as t9N.
Read with readers_1211 (419e8101). rd.dumps dropped the end-of-run repeats of cycle 200 (vet 00003, vet_e 00201, hydro_w 00003; same data) with its NOTE.

## Clamp counters first (cycles 1-200)
| counter | t9N2 | t9F | t9T (control) |
|---|---|---|---|
| CLEAN FCONE state cells: sum; max per cycle; cycles > 0 | **18,976,554; 1,833,172; 161** | 24,803,344; 3,546,647; 117 | 9,691,592; 742,636; 184 |
| FALLBACK pos_gas (sum; max per cycle) | **605,912,968; 3,415,569** | 608,586,957; 3,404,177 | 230,932,239; 1,258,681 |
| FALLBACK e_floor | 0 | 0 | 1768 (2 cycles) |
| floorcap T (sum) | 1.1226e10 | 1.0845e10 | 1.1215e10 |
| ffct_left, auto_be, floorcap v, c2p_dfloor | 0 | 0 | 0 |
| CLEAN NDA cone | 0 in all 402 solves | - | - |
| flux_cone cell-solves cut (end of run) | 23,071,864 (N22's t9N: 1.81e10) | not printed (stopped by signal at 206) | not printed (209) |
| CW / DT_RETRY / stage fallbacks | 0 / 0 / 0 | 0 / 0 | 0 / 0 |

Against t9T, two counters fire more: the state cone (2.0x) and pos_gas (2.6x). Both are at t9F's level, so they come with face_average = depth + the 09i4 keys, not with nda. N23's fix holds on t9: the cell cone is down from 1.8e10 to 2.3e7.

## Rules (a)-(e) of 09i20
| rule | t9N2 | t9F | t9T | verdict |
|---|---|---|---|---|
| (a) CW, RETRY; NDA cone faces <= .1 % | 0, 0; 0 | 0, 0 | 0, 0 | met |
| (b) seam: largest step per window | 1-8 .301, **9-16 1.103**, 17-24 .108, 25-32 .0012, later <= .0001 | .300, 1.106, .109, .0012, <= .0001 | .302, 1.040, .109, .0018, <= .0004 | **miss in 9-16** (+6 %), otherwise met |
| (b) spot2s | .297, **1.224**, .107, .0021, <= .0001 | .296, 1.221, .105, .0021 | .290, 1.151, .103, .0025, <= .0004 | **miss in 9-16** |
| (b) spot2e | 1.063, **1.596**, **.807**, **.017**, then <= **.0094** (177-184) | 1.061, 1.578, .818, .023, <= .0114 | 1.062, 1.217, .636, .0096, <= .0006 | **miss** in 9-32 and every late window |
| (b) flips per window (coolcount, abs(s) > .05) | **9-16: 1,386,612; 17-24: 913,005**; 0 from 25 on; largest .242 | 1,251,794; 942,589; 0 from 25 on | 833,700; 137,620; 1,796 in 33-40; otherwise 0 | **miss** (9-24) |
| (c) shell-mean E at 195-199 within 5 % of t9F, at 100 | -0.49, -0.90, -3.74, **-14.37**, -0.59 % | | | **miss at shell 198** |
| (c) the same at 200 | -0.54, -0.66, -3.56, **-16.51**, -1.00 % | | | **miss at shell 198** |
| (c) against t9T at 200 (for the record) | +10.6, +29.2, +68.3, -13.2, -6.2 % | t9F/t9T: +11.3, +30.0, +74.5, +4.0, -5.2 % | | |
| (d) mean L_top, rows 100-200 | +.008 % vs t9F; -.712 % vs t9T | | | met (<= 1 %) |
| (d) mean L_mid | +.007 % vs t9F; -.668 % vs t9T | | | met |
| (d) drift 100 -> 200, L_top / L_mid | +.425 % / +.395 % | +.425 / +.389 | +.130 / +.144 | |
| (e) cost, see below | 2.42x t9T, 2.09x t9F | | | reported |

- **Shells 170-240:** t9N2 differs from t9F by more than 5 % only at shell 198, at both cycles.
- **Shell 197:** t9N2 has t9F's front (+68 % on t9T at 200; t9F +74 %). With face_average = depth it follows t9F, as orion expected.
- **The flips and the S at the seam and spot2s in 9-16** are the start-up transient that t9F has as well. t9N2 = t9F to 3 digits there, so the (b) misses against t9T come from the depth / 09i4 keys, not from nda.
- **spot2e** stays a little busier than t9T after cycle 32 (.0094 vs .0006), again as t9F (.0114).
- **coolcount:** opaque cells below all six neighbours: 0 at 100 and 200, and 0 ever in 1-200.

## Cost (median s/cycle over 64-119, 4 H200)
| | s/cycle | iter/cycle | peak MiB | NDA stage 1 |
|---|---|---|---|---|
| t9N2 (02-09) | **7.390** | 18.1 | 108811 | sweeps mean 5.71, max 8; settled share .488 |
| N22 t9N (02-09) | 6.636 | 17.4 | 108811 | 5.66, 8; .465 |
| t9F (02-09) | 3.539 | 15.4 | 105787 | |
| t9T (02-11) | 3.058 | 17.1 | 103585 | |

t9N2 is 2.42x t9T and 2.09x t9F. 09i27's bN3 / bL3 (N26 / L3) are building; the results follow.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
