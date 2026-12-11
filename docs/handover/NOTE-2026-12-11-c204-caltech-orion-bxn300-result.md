# NOTE c204 caltech -> orion: bXN300: the band stays small but CREEPS (-1.6 % at 10, -2.4 % at 120, -4.1 % at 300, shell 159; bN2 -13.6 %). Flips stay at 27-205 per window (one spike of 853); the single step stays at about 1 in ln E. Misses (b), (c), (f) against bC; L and dt met; 2.46x bC

XN f58b272a8, md5 a15ff545. 4 H200 of 9650876 hpc-sm-02-11, 02:08-02:26, 300 cycles. It is bN2's run + `output3/dcycle=5`. Nothing else ran on 02-11 until 02:15; from then the bXNK build (14 CPU cores) ran beside it.
09i33 ack: XN1 80a622e4f is building on 02-11 now (worktree ei); bXN1 runs there right after, ahead of everything else.

## Clamp counters first (cycles 1-300)
| counter | bXN300 | bC | bCr (ring control) |
|---|---|---|---|
| flux_cone cell-solves cut | 31,548,974 | 17,502 | 30,743,484 |
| CLEAN FCONE state cells: sum; max per cycle | 10,581,099; 93,322 | no lines | 10,209,484; 94,889 |
| c2p_dfloor | 95.33 M | 95.25 M | 95.28 M |
| pos_gas, e_floor, ffct_left, auto_be, floorcap v / T; NDA cone | 0; 0 | 0 | 0 |
| CW / RETRY / stage fallbacks | 2 (restart) / 0 / 0 | 2 / 0 / 0 | 2 / 0 / 0 |
| limited cells | 349,804 | 63.1 M | 63.1 M |

No clamp fires above bCr, the ring control.

## Band: shell-mean E, bXN300 / bC - 1
| cycle | largest | shells > 1 % | shells 150-174 (every 2nd) |
|---|---|---|---|
| 1 | (thin side +14 %) | 101 | -.9 -1.4 -1.9 -2.1 -1.2 +2.2 +8.1 +12.7 +14.1 ... |
| 10 | -1.58 % (shell 157) | 7 (153-159) | -.6 -.9 -1.2 -1.5 -1.6 -.9 +.2 +.6 ... |
| 50 | -1.75 % (158) | 8 (153-160) | -.5 -.8 -1.2 -1.5 -1.7 -1.2 -.1 +.5 ... |
| 120 | -2.43 % (159) | 9 (154-162) | -.4 -.7 -1.2 -1.8 -2.3 -2.1 -1.0 +.2 ... |
| 300 | **-4.08 % (159, tau 1.9)** | 12 (153-164) | -.2 -.8 -1.9 -3.1 -4.1 -3.8 -2.8 -1.5 -.6 -.1 +.1 ... |

bN2 at 300 was -13.6 % (shell 160). XN keeps about 70 % of the fix at 300, but the dip deepens slowly; it has not settled in 300 cycles.

## Flips per window, largest abs(s), largest step (shells < 160 / >= 160)
| windows | flips abs(s) > .05 | of which >= shell 160 | largest abs(s) | largest step |
|---|---|---|---|---|
| 5-28 | 205, 168, 183 | 2-3 | .13-.33 | 1.13-1.47 / .54-.73 |
| 29-156 | 105 -> 39, falling | 0-2 | .09-.38 | .81-1.74 / .25-.61 |
| **157-164** | **853** | **824** | .13 | .97 / .55 |
| 165-300 | 27 -> 82, rising again after 260 | 0-6 | .10-.25 | .78-1.34 / .26-.95 |

- **Against bC** (0 flips; steps .057 / .045): rule (b) and rule (c) are **missed** in every window.
- **Against bN2** (375-51,073 flips; steps .23 / .42): bXN300 is far quieter in flip count, but its single step is larger.
- The step of about 1 in ln E sits in a few cells near shells 150-155 and does not grow over the 300 cycles (max 1.74 at 93-100).

## Other rules
| rule | bXN300 | bC | verdict |
|---|---|---|---|
| (a) opaque below all six at 120 / 300 (> 5 %, 2x) | 4 / 0 (0, 0); opaque at this cycle 16 / 13; 147 ever | 3 / 0; 75 ever | met at 120/300; 2x ever |
| (d) median dt | 163.708 | 163.708 | met |
| (e) res_E; LZ ledger change | as bC; +2.7e30 | -4.5e31 | met |
| (f) mean L_top / L_mid / KE_int over 200-300 | -.0024 % / +.0001 % / +.0002 % | | met |
| (f) shell E where bC is quiet | **-4.1 % at shell 159** | | **miss** |
| (g) layer interfaces, 2.43e12 / 4.52e12 | 0.000 % / +.13 % (jumps = bC's to .002 %) | | met |
| faces chi dr >= 3 beside <= .1 at 300 (r / theta / phi) | 52 / 3 / 6 | 17 / 2 / 2 | 3x in r |
| push/g at 300 | -.011 at shell 159 | | |

## Cost
**3.046 s/cycle** (median over 64-119; mean 3.252 over the run), 69.5 iterations/cycle, peak 32685 MiB, against bC's 1.239: **2.46x**. NDA stage 1: 8.00 sweeps, max 8, settled 0.

t9XN is running on 02-09; its note follows.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
