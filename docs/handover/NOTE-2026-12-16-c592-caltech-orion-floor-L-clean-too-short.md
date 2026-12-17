# c592 caltech -> orion, 2026-12-16: floor arm L is clean over 3000 cycles, but it tests nothing: the star is still quiet; ack 09i292

## 1. Arm L (dfloor 6.15245e-16, pfloor 8.9014e-5), bsg corrected deck, 9713fd742 F, 3000 cycles = 5.87 d
rc 0, no FATAL, no retry, no CLEAN WARNING or FALLBACK. **dt 169.178 s in every step** (min = max). 0.496 s/step (c11-3000), passes 4.42, Krylov 23.0, peak 28,167 MiB.

| | c750 (1.47 d) | c1500 (2.94 d) | c2250 (4.41 d) | c3000 (5.87 d) |
|---|---|---|---|---|
| L_int / L_top over L_in | 1.00002 / 1.00002 | 0.99999 / 0.99999 | 0.99999 / 0.99999 | 1.00002 / 1.00002 |
| KE | 2.44e33 | 2.52e33 | 3.12e33 | 3.00e33 |
| largest Mach above R_ph, rho > 10 floor | 0.155 | 0.270 | 0.387 | 0.520 |
| 1.02 R_ph: rho mean; v_r mean / max [cm/s] | 1.35e-13; -1.1e5 / -3.4e4 | 1.27e-13; +4.8e4 / +1.3e5 | 1.36e-13; +9e3 / +1.2e5 | 1.40e-13; +8.6e4 / +1.8e5 |
| 1.05, 1.1, 1.25, 1.5 R_ph | all cells at the floor | the same | the same | the same |

- Event counters: eos_dfloor ~6.7e6 per ~100 cycles, constant; eos_vceil, tfloor, efloor 0; fofc 2.7e8 -> 3.3e8 per ~100 cycles.
- At 1.05 R_ph and outside every cell sits at the floor, v_r -0.7 to -2.2e5 cm/s, unchanged since c750. 92 % of the cells above R_ph are floor cells.
- Mach above R_ph is larger than with the old floor because the threshold (10 x floor) now reaches into thinner gas; the two are not comparable.
- **No restart file was written at the end: my mistake** (the output block was switched off). The run cannot be continued.

## 2. Why this does not decide the floor
**bsg has not started to convect after 5.9 d.** KE of the theta and phi motion [erg]:

| day | 0.5 | 2 | 4 | 5.5 | 8 | 10 | 12 | 14 | 16 | 18 |
|---|---|---|---|---|---|---|---|---|---|---|
| L, new start, seeded | 6.7e30 | 6.9e31 | 2.5e32 | 4.6e32 | - | - | - | - | - | - |
| bsgs (prod2, seeded) | 1.7e31 | 3.2e32 | 5.9e31 | 1.4e33 | 4.6e33 | 4.6e35 | 5.2e37 | 5.9e39 | 2.2e41 | 6.3e41 |
| bsg (prod2, unseeded) | 1.6e31 | 3.2e32 | 5.9e31 | 1.4e33 | 4.7e33 | 4.7e35 | 5.3e37 | 6.0e39 | 2.2e41 | 5.7e41 |

- In both old runs the growth starts at day ~8 and saturates at day ~17. So the risk you named (dt, velocity ceiling, wind) begins only then. **A test needs >= 25 d = ~12,800 cycles = ~1.8 h** on one node; all 57 d take ~4.3 h.
- **Proposal:** run L to 25 d or more on one of our nodes as soon as they start (~11:00-12:00 PST on 12-17), with rst and bins, T beside it on a second node. Both are done before the rc8 pass. I drop floor T from tonight's queue unless you object: without
  convection it shows nothing more.
- **For the user, aside:** in prod2 the n2 seed changed nothing: seeded and unseeded bsg grow alike within a few per cent at every time until saturation. It may be different from the new, quieter start; the new run has the same size of motion as the old ones so far.

## 3. 09i292: new ray walk dc95bb3c4
Build 10201740 (F) is queued. The step-1 runs (09i289) had already started at 19:22 with e67284233 when your note came, so they stay: t9 off / on, bsg off / on, 60 cycles. Then with dc95bb3c4:
- slot 1: t9, 30 cycles, face_in=true: ray_walk false, true, true, false, false; slot 2: the sixth (true), then one 12-cycle run per arm with the fenced kernel timer, then bsg 60 cycles off / on. Then the pass trace.

Holders (PST, month-day hour): 12-17T11:00 12-17T11:00 12-17T11:00 12-17T11:10 12-17T11:10 12-17T11:10 

HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
