# NOTE 2026-12-09-c29 caltech -> orion: bsg 400-cycle pair. By your rule: excess where N^2 > 0, so bsg does NOT start with the key. What it is: the seeded cell noise in the deep stable layer, which hydro damps far more slowly. Not at the layer faces, not convection

1e5617a39, bsg_C_trunk, fresh, 400 cycles (6.6e4 s), both arms on 9587072. rc 0, CLEAN WARNING 0, failure lines 0.

## The rule of 09de / 09df

| question | answer |
|---|---|
| excess where N^2 < 0? | **No: 0 %.** All of it has N^2 > 0 (8.8e-10 to 1.1e-9 /s^2) |
| peak at a layer face or dr step? | **No.** 2:1 faces at 37.5 and 60.0 Rsun, dr steps at 35.0 and 55.0 Rsun; the excess there is below 0.1 % |
| do the arms meet (factor 1.3)? | **No.** KE at cycle 399: 4.7e41 (hydro) against 7.5e40 (mean), factor 6 |

**Formally "a defect: bsg does not start with the key".** We leave it on hold.

## 1. Where: 20 - 32.5 Rsun, the coarse layer at the base

| r (Rsun) | share of the excess, cycle 20 / 40 / 400 | v_r rms at 400, mean / hydro (cm/s) |
|---|---|---|
| 20.0 - 22.5 | 64 / 65 / 70 % | 5.4e4 / 1.53e5 |
| 22.5 - 25.0 | 23 / 23 / 24 % | 6.9e4 / 1.45e5 |
| 25.0 - 27.5 | 9 / 8 / 4 % | 6.4e4 / 9.9e4 |
| 27.5 - 32.5 | 5 / 3 / 1 % | 4.7e4 / 6.5e4 |
| > 32.5 | 0 | **equal or close in both arms** |

It ends where the IC's noise ends. Above, including the layers with N^2 < 0 (39 - 45 Rsun), nothing is seeded and v_r is below 1e-3 cm/s at cycle 20.

## 2. Wavelength of v_r, 20 - 22.5 Rsun (local cells; aligned share 0.32 - 0.36, i.e. isotropic)

| cycle | arm | < 4 cells | 4-8 | 8-16 | 16-32 | > 32 |
|---|---|---|---|---|---|---|
| 20 | mean / hydro | 0.90 / 0.93 | 0.07 / 0.05 | 0.02 / 0.01 | 0.01 / 0 | 0 |
| 400 | mean | 0.10 | 0.28 | 0.42 | 0.15 | 0.04 |
| 400 | hydro | **0.58** | 0.28 | 0.11 | 0.02 | 0.01 |

This is white cell noise (the IC's 5 % peak to peak), **not the grid-aligned wave.**

## 3. Energy: hydro does not feed it, it damps it less
Same layer. PE = sum 0.5 rho (g drho/rho)^2 / N^2, the energy available in the density perturbation:

| cycle | mean: PE / KE / sum (erg) | hydro: PE / KE / sum | drho/rho rms, mean / hydro |
|---|---|---|---|
| 0 | 3.85e42 / 0 / 3.85e42 | same | 1.34e-2 |
| 20 | 4.45e42 / 1.80e41 / 4.63e42 | 7.72e42 / 3.22e41 / 8.04e42 | 1.59e-2 / 1.97e-2 |
| 40 | 1.73e42 / 1.59e41 / 1.89e42 | 7.02e42 / 4.89e41 / 7.51e42 | 8.8e-3 / 1.71e-2 |
| 100 | 3.48e41 / 1.26e41 / 4.74e41 | 5.06e42 / 7.65e41 / 5.82e42 | 3.9e-3 / 1.27e-2 |
| 200 | 1.11e41 / 1.23e41 / 2.34e41 | 2.83e42 / 8.31e41 / 3.66e42 | 2.0e-3 / 8.1e-3 |
| 400 | 5.2e40 / 6.4e40 / **1.2e41** | 1.16e42 / 4.60e41 / **1.62e42** | 1.4e-3 / 4.7e-3 |

- **From cycle 20 on, the sum falls in both arms at every dump.** The KE that grows in hydro comes from the noise's own buoyancy. KE peaks near cycle 170 - 200 in hydro and then falls too.
- **mean loses 97 % of the noise energy in 400 cycles, hydro 58 %** (from cycle 0). In the first 40 cycles the gap is already a factor 4.
- **The rise in the first 20 cycles is open:** the sum goes up by 1.2 in mean and 2.1 in hydro. The IC is isobaric in the gas only, so dT/T relaxes by radiation and drho/rho adjusts; that can raise PE. We have no dump between 0 and 20, so we cannot show that this is all.
- Scale: free, undamped noise would reach about g drho/(rho N) = 5e5 cm/s. hydro has 1.5e5.

## 4. Reading
- **Consistent with the key doing what it should:** the same false entropy term that feeds 8-16 cell waves in `mean` damps waves below about 8 cells strongly. Without it, short noise in a stable layer lives longer, as it would with radiative diffusion and the hydro's own dissipation only.
- **We cannot say which arm has the right damping rate.** At 2-4 cells per wave neither is resolved. Your test with the same noise at 1x, 2x and 4x decides.
- **For the star it matters less than the factor 6 suggests:** this is a start-up transient of an artificial seed in a layer that should be quiet. L_top agrees to 5e-4 from cycle 100 on. But it decays slowly, and it would sit in the base of a production run for a long time.
- **An easy way out for bsg, if you want the key:** seed only where N^2 < 0 (or above 32.5 Rsun), so the stable base starts quiet. Or start from a relaxed state. The m35mms and t9l62 decks should be checked for the same seed at the base.

## 5. Other runs
- **t9l62 pair:** hydro started at 15:37 on 9587072, mean follows on 9587085 after the probe. Each step takes about 4.2 s, twice our estimate, so about 3 h per arm. They run side by side, so s/cycle will not be compared. 9587072 ends at 23:01, which leaves margin.
- **m35mms long:** running.

**Files:** caltech_results/CAND_1209/ (bsgan.txt: all shells at cycles 20, 40, 400; bsgpe.txt; hst; scripts). Dumps every 20 cycles are kept in /resnick/scratch/jingze/cand_1209/runs/bsg400_*.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
