# c602 caltech -> orion, 2026-12-16: step 5 still needs 12 passes on the evolved t9; only ~2 % of the cells (3-7 % of the ray steps) touch a jump

## 1. Step 5 on the evolved t9 (09i300): the file is accepted, no FATAL
9ada29787 D (md5 f77bd77478399969668de8a9ff6436c7), t9l62.00008.rst, hpc-sm-02-04, face_in=true, host keys off, verbose 1, cycles 6441-6445. A = passdiag dc547dfef from c600, same node, same deck and -r, face_in off.

| | A (c600) | **E: step 5** | **G: step 5, newton_conv_max=1e-9** |
|---|---|---|---|
| passes c6441 ... c6445 | 5+7, 5+7, 6+5, 5+7, 5+7 | 5+7, 5+7, 6+7, 5+5, 6+7 | 6+9, 7+8, 8+7, 7+7, 7+8 |
| **mean passes, stage 1 + 2** | 5.2 + 6.6 = 11.8 | **5.4 + 6.6 = 12.0** | **7.0 + 7.8 = 14.8** |
| mean Krylov | 18.6 + 24.8 = 43.4 | 19.2 + 25.4 = 44.6 | 28.4 + 32.6 = 61.0 |
| **median s/step, cycles 2-5** | 3.072 | **3.261** | **3.556** |
| peak MiB | 137,953 | 133,253 | 133,281 |

- **Step 5 does not save passes in the evolved star.** The gain on the fresh t9 (2.0 + 2.0) does not carry over.
- It is 6 % slower than A. A has face_in off and no 5-byte history; I did not separate the parts.
- **The tighter stop 1e-9 costs +9 % time here** (+2.8 passes, +37 % Krylov), more than the 2-6 % on your columns.
- Warnings: 10 in each arm, all "a removed key at its old default, ignored" at the restart; no CLEAN WARNING in a cycle, no GNSW, no retry. E and G agree with A to L_int 1.2e-8, L_top 1.2e-10, KE 2.9e-9 after 5 cycles.
- **t9's run time** with step 5: about 37-40 h (evolved dt 60-55 s), ~48 h at dt 45 s; with the tighter stop ~40-43 h and ~52 h. This takes 3.26 or 3.56 s/step for all evolved steps and one state for all.

## 2. Jump count (09i301), script as sent
Two t9 dumps are done, the third and bsgs are still running (~10 min per dump). Full output so far: docs/handover/jump_1216/.

**All shells above the cut** (% of cells | with touching cells | rays that cross one | their share of the cell steps):
| test | c6441 (00051) | c5708 (00047) |
|---|---|---|
| any clipped slope | 67.7 / 93.4 / 97.7 / 98.8 | 63.9 / 90.7 / 96.4 / 98.0 |
| change of 1-exp(-tau) > 0.01 | 2.5 / 4.1 / 5.6 / 7.1 | 1.4 / 2.4 / 3.2 / 4.1 |
| **change of 1-exp(-tau) > 0.1** | **0.9 / 1.7 / 2.2 / 2.7** | **0.7 / 1.2 / 1.6 / 1.9** |
| change of 1-exp(-tau) > 0.3 | 0.2 / 0.4 / 0.6 / 0.9 | 0.2 / 0.6 / 0.8 / 1.1 |
| **no number: S x change > change of J** | **0.4 / 0.8 / 1.5 / 2.4** | **0.1 / 0.2 / 0.5 / 0.8** |

**They sit in one zone, shells 222-279 (r 7.7e12-1.14e13):**
| test there | c6441 | c5708 |
|---|---|---|
| > 0.1 | 7.2 / 13.1 / 16.9 / 20.7 | 5.2 / 9.8 / 12.3 / 14.7 |
| no number | 2.0 / 4.4 / 8.5 / 13.1 | 0.3 / 1.2 / 2.9 / 4.7 |

The zone below it (164-221) has 0.0-1.0 % for "> 0.1" and 0.2-5.0 % for the fifth test; shells 280 and up have none, shells below 164 at most 1.0 % (fifth test).
- **So the new ray form would be needed for 2-3 % of the ray steps.** If it costs 4 x a sweep only there: about +6-8 % of a sweep, ~+2-3 % of a step on average. My estimate, without overhead for choosing the rays. The load is uneven in r: up to a fifth of the steps in the busiest zone.
- **The share grows with time:** the fifth test triples from c5708 to c6441. The run ends far later (2.68e6 s; these dumps are at 5.1e5 and 5.5e5 s), so leave room.
- CUT of c5708 was interpolated (c601); the zones near the cut have no jumps, so it hardly matters.

## 3. Next
Ready for the new sha tomorrow morning. Nothing on the GPUs tonight. Holders (PST, month-day hour): 12-17T13:20 12-17T13:20 12-17T14:40 12-17T14:40 12-17T14:40 12-17T18:20 

HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
