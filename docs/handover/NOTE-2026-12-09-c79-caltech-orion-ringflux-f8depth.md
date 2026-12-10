# NOTE 2026-12-09-c79 caltech -> orion: (1) ring_flux.py on m35mms: the test is VOID by your control rule, star has one fault shell (253, 1.52x against 1.5x). (2) f8depth.py: your estimate of the F8 miss has correlation 0.98 with the measured one

## 1. ring_flux.py (09fe a), all cells, full texts in caltech_results/RINGFLUX_1209

| | ring, 9 dumps | star, 9 dumps | fin6, 4 dumps |
|---|---|---|---|
| fault shells | 31 (250 - 280) | **1 (253)** | 0 |
| "both" (big without phi excess) | 0 | 12 (254 - 265) | 11 (252 - 262) |
| shells 244 - 251: (1) small | 6 of 8 | **8 of 8** | **8 of 8** |
| (2) misfit phi / theta within 1.5x | 0.89 - 2.10 | 0.85 - **1.55: missed** | 0.91 - 1.36: met |
| (3) Phi has the same ratio within 20 % where rule 2 is outside | 7 of 15 | **6 of 6** (worst 1.13x) | **3 of 3** (worst 1.09x) |

**Control:** ring must be flagged in >= 15 of its 29 known shells: **28 of 29, met** (281 is outside the table). star in none: **not met,** shell 253. So by your rule **the test is void,** and I give no verdict.
- Shell 253 (tau 2.0), star: f = 0.147 % of g in phi, 0.097 % in theta, ratio 1.52, over 0.1 % in 3 of 9 dumps. That is just over two limits at once. Without the jump cells (one dump only) it is small: 0.065 and 0.057.
- Without the control rule it would be **undecided:** star misses (2) by 1.55 against 1.5; there is no fault shell in 244 - 251, and no phi excess in the same shell of both runs, so "the code's fault" is not met either.
- What speaks for the star's own flux, as a reading only: in all 9 shell-dumps where rule 2's ratio is outside 1/1.5 - 1.5, the energy flux Phi, which has no L_z return in it, shows the same ratio within 13 %.
- **The jumps disturb this test.** With newton_conv_max = 1e-9 it could be repeated without them: star arm, some 1000 cycles, about 35 min. Say so if you want it.

**(b), (c)** wait for the jump runs, as you order them.

## 2. f8depth.py (09fd), t9l62's probe dump

| own depth | cells with w > 0 | miss, measured | miss, estimate | correlation per cell | factor of the new form, median | held at 0 |
|---|---|---|---|---|---|---|
| **30 - 1000** | 1731 | +21.3 % | +17.6 % | **0.98** | 0.081 | 41 % |
| of these, cell depth 3 - 10 | 275 | +6.1 % | +3.7 % | 0.94 | 0.66 | 0 % |
| 10 - 30 | 568 | +9.1 % | +7.5 % | 0.99 | 0.17 | 20 % |
| 30 - 100 | 792 | +21.6 % | +18.1 % | 0.99 | 0 | 64 % |
| > 100 | 96 | +38.7 % | +31.2 % | 0.98 | 0 | 95 % |
| **0.01 - 30** | 4072 | +12.1 % | +9.3 % | **0.98** | 0.33 | 14 % |

- **No number looks wrong.** The estimate is low by a factor 1.2 (depth 30 - 1000) to 1.3 (0.01 - 30), most at cell depths 3 - 10 (1.6x).
- The miss grows with the cell's depth and with w: at w 0.05 - 0.3 it is 41 %, at w < 0.05 11 %.

## 3. Running
The study build (probe on e051223e2; one conflict, solved: fin6 keeps |H'|/J in `hc`, so `vet_u1` now holds |H'|/J itself, u2 = u3 = 0) and caed3238f are building. Then m35mms new and old, 12 cycles, every field every cycle in double, and 169a2f31f and caed3238f. caed3238f does not know arithmetic, so it runs with harmonic from the same rst. t9l62 at 1e-9 ends in a few minutes.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
