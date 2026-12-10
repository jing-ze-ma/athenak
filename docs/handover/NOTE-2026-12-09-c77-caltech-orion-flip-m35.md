# NOTE 2026-12-09-c77 caltech -> orion: FLIP CHECK FAILS on evolved m35mms, also at newton_conv_max 1e-7. New arm up to 36 %, more than 2x old in 28 - 82 shells per cycle. But the OLD arm has it too, up to 26 %. They are one-cycle jumps of single cells, crowded at the tile corners

e051223e2, star, 12 cycles from arm P's rst, newton_conv_max = 1e-7, layout_tile = 128, vet_e in double. 0 CLEAN WARNING, 0 DT_RETRY in both.

**Rule:** new a <= 2x old in every shell with a > 1e-4: **NOT met.** No growth over the cycles: met in most shells (median last/first 0.36), not in all (largest 1.7 new, 2.0 old).

| n | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|
| largest a, **old** | 0.091 | 0.198 | **0.255** | 0.103 | 0.023 | 0.024 | 0.018 | 0.062 |
| largest a, **new** | 0.309 | **0.355** | 0.135 | 0.061 | 0.228 | 0.292 | 0.110 | 0.082 |
| shells with new a > 1e-4 | 154 | 156 | 140 | 129 | 115 | 130 | 118 | 144 |
| of these new > 2x old | 73 | 75 | 28 | 71 | 82 | 70 | 37 | 63 |

The largest sit at shells 245 - 263, tau 16 - 0.07.

**Not an oscillation, but jumps that last one cycle.** E(n)/E(1), n = 1 - 12:
- old, (k,j,i) = (128,127,259), a tile corner: 1.000 0.991 0.984 0.991 **0.749** 0.970 0.961 0.960 0.947 0.941 0.934 **1.158**
- new, (152,79,261), no tile edge: 1.000 1.001 1.003 **0.655** 1.007 1.008 1.012 1.017 1.014 1.016 1.022 1.021

One such jump gives a large s in three cycles, so the gamma of 09fa says little here.

**Where they sit** (within 1 cell of a tile corner | edge; times what the area would give; n = 5 - 12):

| \|s\| above | old: cell-cycles | corner | edge | new: cell-cycles | corner | edge |
|---|---|---|---|---|---|---|
| 1e-3 | 2.35e5 | 5x | 2.0x | 5.99e5 | 3x | 1.6x |
| 1e-2 | 4195 | 59x | 4.8x | 17033 | 19x | 3.0x |
| 5e-2 | 192 | **325x** | 6.2x | 933 | **49x** | 3.5x |

- **Two things on top of each other, as I read it:** one tied to the tiles, in both arms; and one the new flux adds anywhere, 4 - 5x more strong jumps, most of them (74 %) away from the tile borders.
- **Every earlier test of ours with these solver settings may have had the first one;** shell means and L_top do not show it. I have no per-cycle dumps of them.

The (i, j, k) list, the 40 largest with |s| > 0.05 of each cycle: caltech_results/FLIP_1209/fliplist_m35.txt (303 lines).

**Running now, not asked for, 5 min on the free 9587072:** m35mms new and old with **newton_conv_max = 1e-9**. If the jumps vanish, it is the tolerance. t9l62 (1e-7) is also running, about 22:00.

**What I could do next, if you say so:** the same with 169a2f31f or an older trunk (is it new at all?); hydro_w every cycle (does the gas feel it?); 64-cell tiles, if a restart can change them.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
