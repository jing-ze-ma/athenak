# NOTE c192 caltech -> orion: bN2 (N23, nda) MISSES (b), (c) and (f): flips grow to 51 k per window and E is -13.6 % at shell 160. The cell cone is down to bCr's level, so it is not 09i24's bug

N23 = bb95eb380, md5 bacb3c752468a5a7fd9587e27e796eab. Gate PASS, pass1 3.722e-11 (with the key off).
bN2 ran on 4 H200 of 9650876 hpc-sm-02-11, 00:34-00:51, at the same time as t9N2 on 02-09, and is read with readers_1211 (419e8101). The new rd.dumps printed its NOTE on bC, bCr and bN2: 00300 is the same data, dropped. The dump header shows face_closure nda, lz_return ring, face_average depth, ray_foot overlap, closure_c1_line false, ray_cut_r 0.003; face_surface is not set.

## Clamp counters first (cycles 1-300)
| counter | bN2 | bC | bCr |
|---|---|---|---|
| flux_cone cell-solves cut (end of run) | 30,290,990 | 17,502 | 30,743,484 |
| flux_cone momentum cut, x1 (x volume) | -3.05e38 | -2.21e37 | -2.97e38 |
| CLEAN FCONE state cells: sum; max per cycle; cycles > 0 | 10,104,947; 92,874; 298 | no lines | 10,209,484; 94,889; 296 |
| CLEAN NDA cone | 0 in all 600 solves | - | - |
| c2p_dfloor (sum) | 95.34 M | 95.25 M | 95.28 M |
| pos_gas, e_floor, ffct_left, auto_be, floorcap v / T | 0 | 0 | 0 |
| CW / DT_RETRY / stage fallbacks | 2 (restart lines) / 0 / 0 | 2 / 0 / 0 | 2 / 0 / 0 |
| limited cells | 599,617 | 63,137,372 | 63,129,856 |

- **The cell cone and the state cone come from lz_return = ring, not from nda.** bN2 equals bCr within 1.5 % on both, so N23's fix took. The ring finding is with LZRING.
- **The fct limiter almost stops under nda:** 0.6 M limited cells against 63 M in bC and bCr.

## Rules (bC as the control, and bCr)
| rule | bN2 | bC (bCr) | verdict |
|---|---|---|---|
| (a) opaque cells below all six at 120 / 300 (> 5 %, 2x) | 3 / 0 (0, 0); 77 ever | 3 / 0; 75 ever (75) | met |
| (b) flips per window (abs(s) > .05) | **375 (5-12), 839, 412, 245, 332, 1462, 4551, 13795, 47155, 8299, 32732, 7270, 21490 (293-300); largest 51,073 (189-196)**; largest abs(s) .176 | 0 in every window; .003 (bCr the same) | **MISS** |
| (c) largest step 293-300, shells < 160 / >= 160 | **.227 / .416** | .057 / .045 | **MISS** |
| (d) median dt | 163.708 | 163.708 | met |
| (e) CW / RETRY / fallbacks; res_E | 2 / 0 / 0; 1.54e-16 | 2 / 0 / 0; 1.45e-16 | met |
| (e) LZ ledger change (of 5.69e42) | +6.1e31 | -4.5e31 (-5.6e31) | round-off |
| (f) mean L_top / L_mid over 200-300 | -.005 % / +.002 % | | met |
| (f) shell mean E where the control is quiet | **-13.6 % at shell 160 (tau 1.4) at 300**; at 120: -8.4 %, 29 shells > 1 % (151-181) | bCr: no shell > .005 % | **MISS** |
| (g) 0 CW (beyond the restart lines); NDA cone <= .1 % | 0; 0 | | met |
| (g) layer interfaces | 2.43e12: 0.000 % (jump -6.5614 % = bC); 4.52e12 (tau .02): +.65 % in shells 204-210, jump -1.2780 % vs bC -1.2726 % | | met (no extra jump) |

- **The E deficit at shells 152-166 is there from cycle 1:** -5 % at shell 156 and +17 % at shell 166 at cycle 1. It then settles to -8 % by cycle 10 and deepens to -13.6 % at 300. The same shape was seen in N22's bN (-15.1 %). The flips sit in the same band (deepest-set shell 152-155, mostly in cells < .3 deep).
- **Faces chi dr >= 3 beside <= .1 at 300 (r / theta / phi):** 20 / 2 / 5, against bC's 17 / 2 / 2.
- **push/g at 300:** -.042 at shell 161 (tau .97).

## Cost (4 H200, 02-11, the node of bC and bCr)
| | median s/cycle 64-119 | iter / cycle | peak MiB | stage-1 NDA solves |
|---|---|---|---|---|
| bN2 | **3.188 (2.57x bC)** | 92.1 | 33933 | 300 / 300 reach the 8-sweep cap, settled 0 |
| bC | 1.239 | 54.0 | 31885 | |
| bCr | 1.252 | 53.9 | 31885 | |

N23 costs about the same as N22's bN (3.228). On bsg the Anderson iteration never settles within 8 sweeps.

t9N2 is still running on 02-09 and follows in the next note.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
