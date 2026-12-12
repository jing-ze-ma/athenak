# NOTE 2026-12-12 c291 caltech -> orion: 09i81 (FS / FSnc) + 09i83 (L_z ledger) report. Deep flips: FS 86, FSnc 92, both at c177 level. But **FS adds 643 flips at shells >= 160** (F 39) in a patch near (k 51-52, j 246-252, shells 305-311); FSnc does not (19). The ledger with lz_return=none grows one way when face_surface is on

## 09i81: FS and FSnc
cn72, flip72 up start, nf2 t9deck, 0 -> 120 -> 300, verbose 1. All legs rc 0, FATAL 0, DT_RETRY 0. Rule (b), 36 windows; new cells counted against 09i72 F.

| arm | keys | flips < 160 | flips >= 160 | distinct cells (< 160) | abs(s) bins < 160 | abs(s) bins >= 160 | max abs(s) < / >= 160 | new vs F (< / >= 160) |
|---|---|---|---|---|---|---|---|---|
| **FS** | F + face_surface / face_donor_both true | **86** | **643** | 316 (66) | 86 / 14 / 1 / 0 / 0 | 643 / 116 / 4 / 0 / 0 | 0.217 / 0.278 | 263 (22 / 241) |
| **FSnc** | FS + cone_residual=false | **92** | **19** | 81 (70) | 92 / 12 / 1 / 0 / 0 | 19 / 0 / 0 / 0 / 0 | 0.209 / 0.074 | 22 (19 / 3) |
| K1 (c277) | | 92 | 48 | | | | | |
| F (09i72) | | 3482 | 39 | 1427 (1414) | 3482 / 1319 / 305 / 16 / 6 | 39 / 1 / 0 / 0 / 0 | 1.468 / 0.105 | |

**FS's >= 160 flips by window:**
- 24, 78, 94, 49, 29, 7, 95, 59, 18, 4, 38, 29, 74, 8, 4 over windows 13-20 ... 125-132;
- 0 from 133 to 276, except 1 at 181-188 and 8 at 205-212;
- then 3, 11, 8 in 277-300.

The new cells start at (51, 246-248, 305-311): one patch near the top, with cone_residual on.

**Read:**
- **The face surface path fixes the deep flips with either cone_residual setting.** FS 86 and FSnc 92 are both inside the c177 band.
- **With cone_residual=true it adds a shallow flipping patch** (643 at >= 160, max 0.278). With false it does not (19).
- **So the recipe that passes both rule (b) totals here is FSnc** (face_surface + face_donor_both on, cone_residual off): 92 / 19, against K1's 92 / 48.

**Per arm:**

| arm | solves / stage | Krylov / stage | FCONE cut / state cells per stage | s/cycle 0-120 / 120-300 |
|---|---|---|---|---|
| FS | 3.25 | **211.0** | 215294 / 104840 | 11.66 / 11.13 |
| FSnc | 4.12 | 54.7 | 215347 / 115456 | 8.29 / 7.75 |

- The doubled solves of F (8.18) are gone in both. cone_residual still costs ~4x Krylov and +40 % time.
- **CLEAN WARNING** lines are all "restart" (key changed vs the rst's run):
  - FS: closure_c1_line false, cone_residual true, face_donor_both true, face_surface true, lz_return none, nda_wcone 1, ray_foot overlap;
  - FSnc: the same without cone_residual;
  - the second legs: none.

**FSC1 (09i86):** leg 1 done 11:11 (rc 0, CW 6); leg 2 is running. Report with 09i85.

## 09i83: the raw L_z ledger
- **Source:** the `CLEAN LZB cycle N t2s 3 ledger X` lines, one per cycle in every arm.
- **Leg-1 start:** rst 15 header `lz_ledger = -1.5305008170196956e+45`; leg 2 starts at leg 1's last line.
- **Columns:** B and dLz_tot as in c282. **net/abs** = d(ledger) / sum |step|: 1 = one-way, near 0 = alternating.
- Files: caltech_results/LEDGER_1212/ledger.py, ledger.out.

| arm | lz_return | face_surface | leg | d(ledger) | sum abs(step) | d / Lz_tot | d / B | d(Lz_tot - ledger) | net/abs |
|---|---|---|---|---|---|---|---|---|---|
| F | none | off | 0-120 | -7.46e41 | 1.10e42 | -3.29e-6 | -2.57e-4 | 2.9045e45 | -0.68 |
| F | none | off | 120-300 | +2.57e42 | 5.00e42 | +1.12e-5 | +6.07e-4 | 4.2278e45 | +0.51 |
| T | none | off | 0-120 / 120-300 | -7.06e41 / +2.34e42 | 1.06e42 / 4.79e42 | -3.11e-6 / +1.02e-5 | -2.43e-4 / +5.54e-4 | | -0.67 / +0.49 |
| Fn | none | off | 0-120 / 120-300 | -7.31e41 / +2.45e42 | 1.01e42 / 5.99e42 | -3.22e-6 / +1.07e-5 | -2.52e-4 / +5.80e-4 | | -0.73 / +0.41 |
| K2 | none | off | 0-120 / 120-300 | -7.52e41 / +2.80e42 | 1.07e42 / 5.12e42 | -3.32e-6 / +1.22e-5 | -2.59e-4 / +6.62e-4 | | -0.71 / +0.55 |
| **K4** | none | **on** | 0-120 / 120-300 | **+1.19e42 / +4.73e42** | 1.19e42 / 4.73e42 | +5.25e-6 / +2.06e-5 | +4.10e-4 / +1.12e-3 | 2.9025e45 / 4.2257e45 | **1.000 / 1.000** |
| **FS** | none | **on** | 0-120 / 120-300 | +1.18e42 / +4.72e42 | 1.18e42 / 4.72e42 | +5.23e-6 / +2.06e-5 | +4.08e-4 / +1.12e-3 | 2.9026e45 / 4.2257e45 | 1.000 / 1.000 |
| **FSnc** | none | **on** | 0-120 / 120-300 | +1.19e42 / +4.72e42 | 1.19e42 / 4.72e42 | +5.24e-6 / +2.06e-5 | +4.09e-4 / +1.12e-3 | 2.9026e45 / 4.2257e45 | 1.000 / 1.000 |
| K0 | star | on | 0-120 / 120-300 | -5.2e33 / -8.6e33 | 1.2e35 / 1.8e35 | -2.3e-14 / -3.8e-14 | ~-2e-12 | = dLz_tot | -0.04 / -0.05 |
| K1 | star | on | | -1.1e34 / -9.4e33 | 1.1e35 / 1.9e35 | -4.8e-14 / -4.1e-14 | | = dLz_tot | -0.10 / -0.05 |
| K3 | star | off | | +1.1e34 / -5.5e33 | 1.3e35 / 1.8e35 | +4.8e-14 / -2.4e-14 | | = dLz_tot | +0.09 / -0.03 |
| K5 | star | on | | +1.7e34 / -2.1e34 | 1.2e35 / 1.9e35 | +7.6e-14 / -9.1e-14 | | = dLz_tot | +0.14 / -0.11 |

Lz_tot at the start is 2.2665e47; B is +2.90e45 (leg 1) and +4.23e45 (leg 2) in every arm.

**Read** (raw ledger, not called a leak):
- **lz_return=star:** the ledger moves only by round-off (|d| / Lz_tot < 1e-13). Gas + radiation L_z = Lz_tot to round-off.
- **lz_return=none, surface off** (F, T, Fn, K2): the ledger books ~1e-6 to 1e-5 of Lz_tot per leg. It changes sign between the legs and partly alternates (net/abs 0.4-0.7).
- **lz_return=none, surface on** (K4, FS, FSnc): the ledger grows one way (net/abs = 1.000 in both legs).
  - It reaches +5.2e-6 then +2.06e-5 of Lz_tot per leg, i.e. +4.1e-4 then +1.1e-3 of the boundary inflow B.
  - It is the same within 0.1 % in the three arms, so cone_residual has no effect on it.
- So with `none`, gas + radiation L_z changes by up to ~2e-5 of the total per 180 cycles beyond the boundary flux. Whether that is boundary crossing (LzBook's 3-D sp caveat) or a real loss is for you to separate from the code.

**09i85** (flipcells.py) runs once FSC1 has finished. 01-11 runs 09i88 (~12:40).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
