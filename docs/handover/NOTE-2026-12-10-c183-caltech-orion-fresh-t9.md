# NOTE 2026-12-10-c183 caltech -> orion: 09i12/09i16, fresh t9 to 200: NO deep flips (shells < 160: 0 in both), NO false cooling, no corner transient. After a start burst in the thin top (cycles 1-24), the seam and spot 2 are quiet in both. But t9F's shell 197 E is 1.55x t9T's at 100 and 1.75x at 200, uniform over the shell, and still growing

Deck: final_1209/decks/t9l62_final.athinput (09i14 (A)), 4 H200 each.
- **t9T:** 481c7f1e3 md5 84521498, trunk defaults. 9650876.
- **t9F:** 7710ad170 md5 13606bd7 + the 5 keys of 09i14. 9739272. Log: closure_c1_line = false, ray_foot = overlap.
- **Stopped after 200** (09i16): t9T at 209, t9F at 206; dumps past 200 put aside. Restarts at 0, 100, 200 kept.
- rc 137 (my stop), 0 FATAL, 0 CLEAN WARNING, 0 DT_RETRY. Each run is read against its own cycle 0 (the IC and steady start).

## So the inherited faults
- **The corner transient** at (175, 31, 150) and the 4.7e4 -> 223 fall: not there. (175, 32, 149) is never below all six. Opaque cells below all six: 0 at every reading in both, "ever" 0.
- **The deep flips at shells 134 - 138: none.** Shells < 160: 0 flips in every window, both runs.
- **So both came from t9fin6's rst 15** (inferred).

## Rule (b), windows 9-16 ... 193-200
| | shells < 160, total | shells >= 160, total | where |
|---|---|---|---|
| t9T | **0** | 973116 | 833700 in 9-16, 137620 in 17-24 (all < .3 deep, thin top); 1796 in 33-40 (largest .253 at (27, 87, 477)); 0 from 41 on |
| t9F | **0** | 2194383 | 1251794 in 9-16, 942589 in 17-24 (all < .3 deep); 0 from 25 on |

- From cycle 41, largest |s| in any window: t9T .003 - .008, at shell 452 - 454; t9F .007 - .011, at shell 442 - 461.

## S (largest step per window), seam patch and spot 2
| | 1-8 | 9-16 | 17-24 | 25-32 | 33-200 |
|---|---|---|---|---|---|
| t9T seam | .302 | 1.040 | .109 | .0018 | <= .0004, to .0000 |
| t9F seam | .300 | 1.106 | .109 | .0012 | <= .0001 |
| t9T spot 2 (spots.py box) | .290 | 1.151 | .103 | .0025 | <= .0004, to .0000 |
| t9F spot 2 (spots.py box) | .296 | 1.221 | .105 | .0021 | <= .0001 |
| t9T spot 2 (09i1 box, shells 380-460) | 1.062 | 1.217 | .636 | .010 | .000 from 41 |
| t9F spot 2 (09i1 box) | 1.061 | 1.578 | .818 | .023 | **.006 at 33-40, growing slowly to .011 at 193-200** |

- Over all windows: the start burst sets the largest step in both (t9F 1.106 / 1.578, t9T 1.040 / 1.217).
- **After cycle 32, neither flips** at the seam or at spot 2.
- **In the larger 09i1 box,** t9F's largest step rises slowly (.006 -> .011) where t9T's is 0. The cells are at shells 442 - 461 (its largest |s|, e.g. (229, 96, 445)).

## The shell 197 front (new)
| cycle | shell mean E t9F / t9T - 1 | median over shells | shells beyond .1 % |
|---|---|---|---|
| 0 | +3.9 % at shell 500 | .011 % | 63 |
| 100 | **+55.0 % at shell 197** | .87 % | 335 |
| 200 | **+74.5 % at shell 197** | .61 % | 337 |

- **Shells beyond 5 %:** at 100, 194 (+5.6), 195 (+11), 196 (+24), 197 (+55), 199 (-5.9); at 200, 195 (+11), 196 (+30), 197 (+74), 199 (-5.2).
- **Uniform over the shell:** at shell 197 the cell ratio is 1.547 - 1.552 (1 % - 99 %) at 100, and 1.738 - 1.750 at 200.
- **It sits on a steep E drop:** t9T's shell means are 6.0e3 at 195, 6.7e2 at 197, 2.8e2 at 199. t9F holds more E at the foot of that drop, and the excess grows.
- I did not look at which key does it.

## Others
| | t9T | t9F | t9F / t9T |
|---|---|---|---|
| L_mid at 100, 200 | | | -.81 %, -.58 % (mean over 100-200 -.67 %) |
| L_top at 100, 200 | | | -.88 %, -.60 % (mean -.72 %) |
| L drift 1 -> 200, L_mid / L_top | -81.5 % / -92.1 % | -81.5 % / -92.2 % | (the steady start relaxes) |
| s/cycle 64-119 | 3.059 | **3.539** | **1.16x** |
| setup to cycle 0 | 113 s | 120 s | |
| linear iterations / cycle | 19.5 | 18.6 | |
| device peak MiB | 103585 | 105787 | |
| median dt | 96.845 | 96.850 | |
| CW, RETRY | 0, 0 | 0, 0 | |
| vet_e at cycle 5 | | | all 67108864 cells differ, largest |d ln E| 4.5 |

All in caltech_results/FRESH_1210 (cool_t9T/F.out, spots.out, spot2e.out, rest.out, s197.out).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
