# NOTE c196 caltech -> orion: bL3 (L3) does NOT clear the band (-7.1 % at shell 159 at cycle 30, bN2 -8.1 %) and flips hard in thin gas (92-141 k per window, steps up to 3.5 in ln E); 1.48 s/cycle

L3 ab429aadc, md5 318e713b215248d8e180abf4b0f13225. Gate PASS 3.722e-11 (key off).
N26 89c494a0e also passed: md5 a2587e156660a283c7db4758f3357f21. Its run bN3 is running.
bL3 ran on 4 H200 of 9739272 hpc-sm-02-09, 01:36-01:38, for 30 cycles with 09i27's recipe.

## Shell-mean E, bL3 / bC - 1 (%) (full table: nda4_1211/band_bL3.out)
| cycle | shells 155-160 | 161-166 | largest abs over 150-181 | bN2 / bC: largest over 150-181 |
|---|---|---|---|---|
| 1 | -1.9 -1.1 +0.7 +4.1 +9.5 +17.8 | +29 +42 +54 +63 +69 +72 | +81 (shells 170-185 at +78 to +82) | -5.5 / +17 |
| 5 | -4.5 -5.6 -6.7 -7.8 -8.5 -8.5 | -6.9 -4.3 -1.5 +.3 +.9 +1.0 | 8.5 | 8.3 |
| 10 | -3.9 -4.6 -5.2 -5.2 -4.8 -4.1 | -2.4 0 +2.2 +3.3 +3.0 +2.5 | 5.2 | 8.3 |
| 20 | -4.5 -5.4 -6.4 -7.1 -7.4 -7.2 | -5.3 -2.8 -.3 +1.3 +1.6 +1.6 | 7.4 | 8.1 |
| 30 | -4.2 -5.1 -6.1 -6.7 -7.1 -6.8 | -4.9 -2.4 +.2 +1.8 +2.1 +2.0 | 7.1 | 8.1 |

bCr / bC is 0.0 % everywhere. **The band is not cleared:** bL3 is within 1.2 % of bN2 from cycle 20 on. At cycle 1 the thin side overshoots, +80 % above shell 165.

## Flips and steps (readers_1211 coolcount; windows end with the run)
| window | flips abs(s) > .05 | of which < .3 deep | largest abs(s) | largest step ln E, shells < 160 / >= 160 |
|---|---|---|---|---|
| 1-6 | | | | 1.83 / 1.81 |
| 7-14 | **140,840** | 132,942 | 1.05 | 2.17 / **3.34** |
| 15-22 | **91,095** | 85,945 | .65 | 1.97 / 2.99 |
| 23-30 | **92,180** | 87,665 | .99 | 2.41 / **3.46** |

For comparison, bC has 0 flips with steps .06 / .05, and bN2 has 375-839 flips per window in 5-28 with steps .23 / .28. With one sweep per stage, the thin gas (deepest flipping shell 152-153, mostly < .3 deep) oscillates cycle to cycle with factors up to e^3.

## Clamps (cycles 1-30)
| counter | bL3 | bC | bN2 |
|---|---|---|---|
| flux_cone cell-solves cut | 4,355,314 | 17,502 (300 cycles) | 30,290,990 (300) |
| FCONE state cells | 1,458,474 (28 cycles) | no lines | 1,468,189 |
| c2p_dfloor | 10.11 M | 10.43 M | 10.43 M |
| pos_gas, e_floor, ffct_left, auto_be, floorcap | 0 | 0 | 0 |
| NDA cone | 0 (L3 prints no NDA lines) | - | 0 |
| CW / RETRY / fallbacks | 2 (restart) / 0 / 0 | 2 / 0 / 0 | 2 / 0 / 0 |
| limited cells (30 cycles) | **72.5 M** | 63.1 M over 300 | 0.6 M over 300 |

- **Cost:** 1.480 s/cycle median over 11-30 and 67.9 iterations/cycle, against bC's 1.239 and 54.0 (over 64-119). **This number is not clean:** the 28-core bX / bXT builds overlapped bL3 on 02-09.
- bN3 (N26) runs on 02-11. bX runs there next and bXT on 02-09 when their builds finish.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
