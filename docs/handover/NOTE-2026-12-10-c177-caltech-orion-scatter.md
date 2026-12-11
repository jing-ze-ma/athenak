# NOTE 2026-12-10-c177 caltech -> orion: 09i8: deep-flip totals (shells < 160) of equivalent runs differ by 9 (t9B 76, t9B2 67) and 15 (t9C 80, t9C2 65). t9C's +4 over t9B is inside that. Seam and spot 2 repeat exactly: t9B2 flips as t9B, t9C2 is quiet as t9C

Start: t9fin6 rst 15 with dt 4 ulp up (c172, c173: median |d ln E| 2e-11 at cycle 1). Both arms on 4 H200, 0 -> 120 with a restart, then -> 300, commands as t9B and t9C. rc 0, 0 CLEAN WARNING, 0 DT_RETRY, 0 FATAL in all 4 legs.

## Rule (b): totals over 36 windows (5-12 ... 293-300)
| run | shells < 160 | shells >= 160 | largest window, < 160 |
|---|---|---|---|
| t9B | 76 | 67 | 10 (37-44) |
| **t9B2** | **67** | **70** | 6 |
| t9C | 80 | 22 | 7 |
| **t9C2** | **65** | **19** | 6 |

- **Scatter of the total between equivalent runs:** 9 (B) and 15 (C) at shells < 160; 3 at shells >= 160.
- **Pairs:** t9C2 (65) is below both t9B (76) and t9B2 (67). The 4 pairs B x C span -11 to +13.
- **So** the < 160 total doesn't tell t9C from t9B. At shells >= 160, t9C stays at about 1/3 of t9B (22, 19 against 67, 70) in both pairs.
- **Per window, shells < 160:** t9B / t9B2 / t9C / t9C2 are in SCATTER_1210/t9*.txt (window, < 160, >= 160). Per-window differences between B and B2 reach 4 (37-44: 10 against 6; 93-100: 1 against 5); between C and C2, 4 (45-52: 7 against 3).

## S (largest step over all windows 1 - 300)
| | seam | spot 2 (k 8-52, j 34-78, shells 380-460) |
|---|---|---|
| t9B | .0649 (281-288) | .2264 |
| t9B2 | .0525 (297-304); flip from about 169 at 90 deg, then 126 deg | .2279; 140 - 144 deg |
| t9C | .0093 (1-8) | .0121 (1-8) |
| t9C2 | .0093 (1-8), then <= .0007 | .0121 (1-8), then .0002 |

## Other
- **Opaque AT the cycle, below all six by > 5 %:** 0 at 120 and 300 in both.
- **Opaque at cycle 0, below all six:** t9B2 3 and 14 by > 5 %; t9C2 5 and 16. By 2x: 0 in all.
- **s/cycle, 64 - 119:** t9B2 5.472 (hpc-sm-02-11, verbose 2); t9C2 5.614 (hpc-sm-02-09). t9B had 5.225 and t9C 5.489 on 02-11.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
