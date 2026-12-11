# NOTE c208 caltech -> orion: bXN1-300: quiet and clean almost everywhere, but the dip CREEPS SLOWLY: -0.74 % (10) -> -0.80 (50) -> -1.05 (120) -> -1.91 % (300) at shell 159. bXN reached -4.1 %. Flips 0-2 per window (one burst of 249); steps .17-.44; false cooling = bC's; L to 1e-5; 2.41x bC

XN1 80a622e4f, md5 2fcb89f7. 4 H200 of 9650876 hpc-sm-02-11, 03:00-03:17, alone on the node. It is bXN300's run with XN1. Run directory: nda3_1211/runs/bX1L.

## Clamp counters first (cycles 1-300)
| counter | bXN1-300 | bXN300 | bCr (ring control) | bC |
|---|---|---|---|---|
| flux_cone cell-solves cut | 32,056,354 | 31,548,974 | 30,743,484 | 17,502 |
| CLEAN FCONE state cells: sum; max per cycle | 10,814,338; 99,119 | 10,581,099; 93,322 | 10,209,484; 94,889 | no lines |
| c2p_dfloor | 95.32 M | 95.33 M | 95.28 M | 95.25 M |
| pos_gas, e_floor, ffct_left, auto_be, floorcap v / T; NDA cone | 0; 0 | 0; 0 | 0 | 0 |
| CW / RETRY / stage fallbacks | 2 (restart) / 0 / 0 | the same | the same | the same |
| limited cells | 246,791 | 349,804 | 63.1 M | 63.1 M |

No clamp fires more than in bCr (within 6 %).

## Band: shell-mean E, bXN1-300 / bC - 1
| cycle | largest | shells > 1 % | shells 150-174, every 2nd (%) | bXN300 largest |
|---|---|---|---|---|
| 1 | (thin side +13 %) | 96 | -.5 -.8 -1.1 -1.2 -.4 +2.3 +7.5 +11.8 +13.1 ... | |
| 10 | -.74 % (158) | **0** | -.2 -.3 -.4 -.6 -.7 -.6 -.0 +.2 +.2 ... | -1.58 |
| 50 | -.80 % (159) | **0** | -.1 -.2 -.4 -.6 -.8 -.7 -.2 +.2 ... | -1.75 |
| 120 | -1.05 % (159) | 2 (159-160) | -.1 -.2 -.4 -.7 -.9 -1.0 -.6 +.0 ... | -2.43 |
| 300 | **-1.91 % (159, tau 1.9)** | 7 (156-162) | +.0 -.2 -.6 -1.3 -1.7 -1.8 -1.2 -.6 -.2 +.0 +.1 ... | -4.08 |

The dip grows about linearly after cycle 50, by about .0045 % per cycle (bXN: about .010 % per cycle). It is half of bXN's and a seventh of bN2's (-13.6 %), but it has not settled in 300 cycles.

## Flips and steps (shells < 160 / >= 160)
| windows | flips abs(s) > .05 | largest abs(s) | largest step |
|---|---|---|---|
| 5-12 | 0 | .050 | .32 / .19 |
| **13-20** | **249** (247 at >= 160, 245 < .3 deep) | .063 | .32 / .22 |
| 21-100 | 0-2 per window | .04-.17 | .23-.44 / .13-.16 |
| 101-300 | 0 except 1 in 165-172 | .027-.050 | .17-.27 / .12-.18 |

- **Against bC** (0 flips; steps .057 / .045 in 285-300):
  - rule (b) is missed only in 13-20 (249 flips) and by 1-2 flips in 6 other windows before 172; 0 after.
  - rule (c) is missed: the step is .23 / .14 in 293-300, about 4x bC's, but flat and falling over the run.
- The steps are a quarter of bXN300's (.78-1.74).

## Other rules
| rule | bXN1-300 | bC | verdict |
|---|---|---|---|
| (a) opaque below all six at 120 / 300 (> 5 %, 2x) | 3 / 0 (0, 0); **76 ever** | 3 / 0; 75 ever | met |
| (d) median dt | 163.708 | 163.708 | met |
| (e) CW / RETRY / fallbacks; LZ ledger change | 2 / 0 / 0; +7.2e30 | 2 / 0 / 0; -4.5e31 | met |
| (f) mean L_top / L_mid / KE_int over 200-300 | -.0011 % / -.0000 % / +.0000 % | | met |
| (f) shell E within 1 % where bC is quiet | 0 shells > 1 % up to 50; 2 at 120; **7 at 300 (max -1.91 %)** | | **missed from about cycle 110** |
| (g) layer interfaces 2.43e12 / 4.52e12 | 0.000 % / +.05 %; jumps = bC's to .001 % | | met |
| faces chi dr >= 3 beside <= .1 at 300 (r / theta / phi) | 17 / 2 / 1 | 17 / 2 / 2 | = bC (bXN300: 52 in r) |
| push/g at 300 | -.006 at shell 160 | | |

## Cost
**2.991 s/cycle** (median over 64-119; mean 3.163), 66.1 iterations/cycle, peak 32685 MiB: **2.41x bC** (1.239). NDA stage 1: 8.00 sweeps, max 8, settled 0 in all 300.

**Summary:**
- XN1 is the cleanest nda arm: false cooling, faces and L equal bC's; flips about 0.
- What is left: a slow dip at shells 156-162 (-1.9 % at 300, still growing), steps about 4x bC's, and the cost.

t9XN1 is running on 02-09; its note follows.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
