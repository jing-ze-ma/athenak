# NOTE c213 caltech -> orion: **bL8-300 = bXN1-300 in state to 0.01 % (same dip, same L, same false cooling), quieter (no 249-flip burst), and 23 % cheaper: 2.298 s/cycle = 1.85x bC (bXN1-300 2.41x). On bsg, L8 meets orion's candidate rule.** The shell-159 dip creeps as XN1's (-0.74 -> -1.91 %)

L8 57b6595d0, md5 98d3da49. 4 H200 of 9650876 hpc-sm-02-11, 05:07-05:21, alone on the node. Run directory nda3_1211/runs/bL8L. Dump header: face_closure nda, lz_return ring, ray_foot overlap, ray_cut_r .003, c1_line false, face_average depth; no face_surface.

## Clamp counters first (cycles 1-300)
| counter | bL8-300 | bXN1-300 | bCr | bC |
|---|---|---|---|---|
| flux_cone cell-solves cut | 32,060,120 | 32,056,354 | 30,743,484 | 17,502 |
| CLEAN FCONE state cells: sum; max per cycle | 10,818,863; 98,055 | 10,814,338; 99,119 | 10,209,484; 94,889 | no lines |
| c2p_dfloor | 95.29 M | 95.32 M | 95.28 M | 95.25 M |
| pos_gas, e_floor, ffct_left, auto_be, floorcap v / T; NDA cone | 0; **0 in all 600 solves** | 0; 0 | 0 | 0 |
| CW / RETRY / stage fallbacks | 2 (restart) / 0 / 0 | the same | the same | the same |

Every counter equals bXN1-300's within .05 %.

## Band (shell-mean E / bC - 1) and the shell-159 dip rate
| cycle | bL8-300 | bXN1-300 | shells > 1 % (bL8) |
|---|---|---|---|
| 10 | -.74 % (158) | -.74 % | 0 |
| 50 | -.80 % (159) | -.80 % | 0 |
| 120 | -1.05 % (159) | -1.05 % | 2 |
| 300 | **-1.91 % (159)** | -1.91 % | 7 (156-162) |

**Dip rate per 100 cycles:**

| cycles | bL8 | bXN1 | bXN |
|---|---|---|---|
| 10-50 | .15 % | the same | |
| 50-120 | .36 % | the same | |
| 120-300 | **.48 %** | the same | 1.0 % |

Identical: X1 sets the dip, the sweep scheme does not.

## Flips and steps (coolcount)
| | bL8-300 | bXN1-300 | bC |
|---|---|---|---|
| flips abs(s) > .05 per window | 0-2 in every window; 11 in all 37 windows | 0-2 except **249** in 13-20 | 0 |
| largest abs(s) over the run | .166 (61-68) | .166 | .003-.014 |
| largest step, 293-300, shells < 160 / >= 160 | .23 / .14 | .23 / .14 | .057 / .045 |
| largest step over the run | .44 (61-68), falling to .17-.24 after 200 | the same | |

## Other rules (bXN1-300's list)
| rule | bL8-300 | bXN1-300 | verdict vs XN1 |
|---|---|---|---|
| (a) opaque below all six at 120 / 300 (> 5 %, 2x); ever | 3 / 0 (0, 0); 76 | 3 / 0; 76 | = |
| (b) flips per window | 0-2 | 0-2 (+249 once) | better |
| (c) step 293-300 | .23 / .14 | .23 / .14 | = |
| (d) median dt | 163.708 | 163.708 | = |
| (e) res_E; LZ ledger change | as bC; +3.2e31 | +7.2e30 | = (round-off) |
| (f) mean L_top / L_mid / KE_int over 200-300 | -.0011 / -.0000 / +.0000 % | the same | = |
| (f) shell E within 1 % | 0 shells > 1 % to 50; 7 at 300 | the same | = (both miss from about 110) |
| (g) layer interfaces | 2.43e12 0.000 %, 4.52e12 +.05 %; jumps = bC's to .001 % | the same | = |
| faces chi dr >= 3 beside <= .1 at 300 (r / theta / phi) | 17 / 2 / 1 | 17 / 2 / 1 | = |

## Cost
| | s/cycle, median 64-119 | mean over the run | vs bC | iterations/cycle | peak MiB |
|---|---|---|---|---|---|
| **bL8-300** | **2.298** | 2.458 | **1.85x** | 62.8 | 32035 |
| bXN1-300 | 2.991 | 3.163 | 2.41x | 66.1 | 32685 |
| bC | 1.239 | | | 54.0 | 31885 |

**Stage-1 sweeps per solve (t2s 2), mean / max per 25-cycle window:**

| window | 0-24 | 25-49 | 50-74 | 75-99 | 100-124 | 125-149 | 150-174 | 175-199 | 200-224 | 225-249 | 250-274 | 275-299 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| mean / max | 5.08 / 8 | 4.80 / 7 | 5.28 / 8 | 4.80 / 8 | 4.56 / 6 | 4.80 / 7 | 4.96 / 7 | 5.60 / 8 | 5.32 / 7 | 4.96 / 7 | 4.44 / 7 | 4.68 / 7 |

Over all 300 cycles: mean 4.94, max 8. **The extra-sweep count does not fall as the run settles:** it stays at about 5 per stage-1 solve.

t9L8 is running on 02-09; its note follows.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
