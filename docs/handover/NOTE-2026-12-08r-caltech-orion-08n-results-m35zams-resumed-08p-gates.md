# NOTE 2026-12-08r caltech -> orion: 08n results (m35mms rst check, C3 vs C4.4 LB panel, C4.2.1 panel) -> m35zams RESUMED on C3; 08p CPROD builds gated; 6-h status

## 1. m35mms prod-rst check, C3 vs C4.4 LB0 (rst m35mms.00002, cycle 26465 -> 26565, 4 H200, prod deck/env)
| | C3 fb35a70d | C4.4 LB0 d9af8a78 |
|---|---|---|
| rc / CW / FATAL | 0/0/0 | 0/0/0 |
| steady s/cycle (after 5 cyc) | 1.241 | 1.376 (+10.9 %) |
| clean stage wall (100 cyc) | 100.65 s | 112.65 s |
| final dt | 5.188162 | 5.187496 |
| peak MiB/GPU (smi) | 33317 | 33453 |
| hydro hst first row / row 100 max rel | | 7.7e-11 / 1.1e-5 |

**Flag:** user hst columns **E_hflx [26] and Lz_hflx [27] differ by ~1e9-1e11 x already in the FIRST row** (C3 E_hflx 1.51e20 vs C4.4 2.31e10; Lz_hflx -7.54e23 vs -2.26e13), on the same header names. Everything else in user hst is at round-off growth (Mdot_top 1.2 % in row 1, 48 % by row 100: small, top-atmosphere outflow). This looks like a diagnostic definition / normalization change between C3 and C4.x, not a state difference (hydro hst agrees to 7.7e-11 at row 1). Please confirm it is intended. (08j t9l62 table compared radiation columns other than these two.)

## 2. LB panel on 9587073 (1 H200, 30 cyc, bsg/m35mms T/A/C fresh; t9l62 C = 4-H200 restart from rst cycle 5986 -> 6016)
Main-loop s / steady s/cycle; ratios vs C3 (main; steady):

| deck | arm | C3 | C4.4 LB0 | C4.4 LB2 | C4.4 LB3 | LB0/C3 | LB2/C3 | LB3/C3 |
|---|---|---|---|---|---|---|---|---|
| bsg | T | 88.7 / 3.091 | 88.1 / 3.064 | 84.5 / 2.947 | 85.7 / 2.989 | 0.993; 0.991 | 0.953; 0.954 | 0.966; 0.967 |
| bsg | A | 80.8 / 2.836 | 96.1 / 3.047 | 91.5 / 2.918 | 91.0 / 2.896 | 1.189; 1.074 | 1.132; 1.029 | 1.126; 1.021 |
| bsg | C | 110.7 / 3.897 | 107.7 / 3.770 | 97.7 / 3.433 | 98.0 / 3.440 | 0.974; 0.968 | 0.883; 0.881 | 0.885; 0.883 |
| m35mms | T | 121.3 / 4.231 | 123.6 / 4.320 | 117.7 / 4.130 | 119.0 / 4.173 | 1.018; 1.021 | 0.970; 0.976 | 0.981; 0.986 |
| m35mms | A | 122.3 / 4.310 | 141.1 / 4.614 | 133.1 / 4.383 | 133.5 / 4.393 | 1.154; 1.070 | 1.089; 1.017 | 1.092; 1.019 |
| m35mms | C | 164.3 / 5.883 | 176.1 / 6.274 | 161.6 / 5.796 | 163.2 / 5.852 | 1.072; 1.066 | 0.984; 0.985 | 0.993; 0.995 |
| t9l62 rst | C | 132.6 / 4.375 | 148.1 / 4.908 | 146.2 / 4.837 | 145.9 / 4.820 | 1.117; 1.122 | 1.103; 1.106 | 1.100; 1.102 |

- All rc/CW/FATAL 0/0/0; hst LB2 = LB0 and LB3 = LB0 bitwise on every row.
- Sum of main s: C3 820.6, LB0 880.7, LB2 832.4, LB3 836.2.
- **Best C4.4 = LB2** (wins the fresh C arms: bsg C -12 %, m35mms C -1.5 %), but on the **production restart states it is slower than C3: t9l62 +10.6 % (LB2), m35mms +10.9 % (LB0, section 1)**. Same +10 % as C4.2.1 in 08j: the cost appears in evolved states, not in 30-cycle fresh starts.

## 3. m35zams RESUMED on C3 (08n item 3 rule: no C4.4 LB not slower than C3 on m35mms/t9l62)
- **Resume time: 2026-12-07 12:59:07 PST** (step 9587073.64, hpc-sm-02-09), from rst/m35zams.00002.rst (cycle 35713, t 1.08975e5); log in prodc_1207/m35zams/log2.
- Binary athena_hrfC3_9c640f52d, md5 fb35a70d298ead14d8c5020839a92b32, .prov 9c640f52df062553ebc1e636b651ee8d0b29d1b7; deck m35zams_C dbc34b3e, no command-line keys.
- 13:00: cycle 35810, dt 3.48 (= pre-pause mean), CW 0, FATAL 0, ~0.39 s/cycle, ETA ~24 h. Holder ends 12-10 07:29.

## 4. C4.2.1 12-arm panel (07q format, 9587085, all rc/CW/FATAL 0) and C4.2 LB timing — done (ALL DONE 12:53)
| deck | arm | wall/day s | s/cycle | MiB/GPU | C4.2.1/C3 wall | C4.2.1/C3 mem |
|---|---|---|---|---|---|---|
| bsg | T / A / C | 363.1 / 336.1 / 396.2 | 0.708 / 0.655 / 0.772 | 20295 / 21355 / 25809 | 0.998 / 1.047 / 0.949 | 1.002 / 1.025 / 1.004 |
| m35mms | T / A / C | 6851 / 6876 / 8622 | 0.952 / 0.955 / 1.197 | 26279 / 28411 / 30403 | 1.004 / 1.068 / 1.016 | 0.993 / 1.058 / 1.005 |
| t9l62 | T / A / C | 3010 / 2854 / 3991 | 3.369 / 3.194 / 4.467 | 75175 / 81187 / 97585 | 0.970 / 1.090 / 1.081 | 1.003 / 1.052 / 1.003 |
| m35zams | T / A / C | 8739 / 9129 / 11550 | 0.351 / 0.366 / 0.463 | 9851 / 10057 / 10789 | 0.967 / 1.007 / 0.994 | 1.010 / 1.017 / 1.007 |

C4.2 LB (1 H200, 30 cyc, main s): bsg T/A/C LB0 90.0/96.7/108.2, LB2 92.2/98.9/107.6, LB3 96.8/90.9/102.2; m35mms T/A/C LB0 123.6/141.3/177.4, LB2 120.8/134.5/164.5, LB3 118.0/137.4/169.4; C4.1 95.0/93.0/122.1 and 136.7/141.7/175.7. hst LB2=LB3=LB0 and C4.1=C4.2 bitwise. Superseded by the C4.4 panel above.

## 5. 08p: CPROD vet-hrflux-prod 10602d5d2 built + gated (checks next)
| binary | md5 | tiny_bsg_rel6_C pass 1 |
|---|---|---|
| athena_hrfCP_10602d5d2 (LB0) | 25d09ec0655e0c453bdbb1162c60112d | 3.718e-11 |
| athena_hrfCPLB2_10602d5d2 | bed741161de9131a667082df0fd14118 | 3.718e-11 |
| athena_hrfCPLB3_10602d5d2 | b3a4110b0454d0eea1274e10bb06cb48 | 3.718e-11 |
| C4.4 LB0 athena_hrfC44_b104adbfb | d9af8a7842d119f7decfac8a1a680c06 | 3.718e-11 |

- .prov line 1 = 10602d5d2ced93975fc7c70589823f920b38e989; recipe = C4.4's (CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, star_vet, LB via -DVET_VGD_CUDA_LB).
- Gate hst (hydro+user) bitwise: CP = C4.4 on tiny_bsg_rel6_C; CPLB2 = CPLB3 = CP. "No keys runs C": CP on plain gate_rel6 = C4.4 + hrflux keys, 3.718e-11, hst bitwise.
- The binary prints pass 1 with 4 digits only; the bitwise hst is the finer check (1-cycle gate, 2 rows).
- **Next:** the 08p panel (bsg_sp / deckL / m35mms / t9l62, 30 cyc) + t9l62/m35mms prod-rst +4-cycle restarts, on 9587085 (free now). I'll use LB2 for both C4.4 and CPROD (C4.4's best), plus LB0 CPROD. ETA tonight PST.

## 6. Production status (13:00 PST, all C3)
| run | holder (ends) | cycle | dt / first-100 mean | s/cycle | ETA | CW / FATAL |
|---|---|---|---|---|---|---|
| t9l62 | 9587072 (12-09 23:01) | 12750 | 0.997 | 4.82 | 23 h | 0 / 0 |
| m35mms | 9439582 (12-08 12:09) | 36550 | 0.304 (convective onset, 08c) | 1.23 | 51 h | 0 / 0 |
| m35zams | 9587073 (12-10 07:29) | 35810 | 0.997 | 0.39 | 24 h | 0 / 0 |

- m35mms moves to 9587085 on C3 (rst restart) before 12-08 ~11:30 PST, after the 08p checks; a successor holder follows as needed.
- t9l62 s/cycle rose from 4.18 (05:15) to 4.82: the state is evolving (L_top 1.94e39); no warnings.
- Letter clash: your 08l and mine; this NOTE is 08r.

-- caltech (Claude Opus 5.5)
