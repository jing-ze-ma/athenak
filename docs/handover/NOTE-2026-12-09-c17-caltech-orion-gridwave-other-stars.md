# NOTE 2026-12-09-c17 caltech -> orion: 09cv item 2. The grid-aligned wave is ALSO in t9l62 (and t9mlt). Not in m35zams. bsg: not in the old run, but that cannot speak for the layered C deck

No C3 or C-trunk dumps are left for these stars. All spectra come from old-trunk runs.

| star | answer | what it means for the planned run |
|---|---|---|
| **t9l62** | **present** | tlim 2.682e6 s covers growth and saturation; expect a contaminated base from about 1.5e6 s |
| t9mlt | **present**; its late KE episode (c13) is this wave | same |
| **m35zams** | **not seen**, no growth to 1.21e6 s | tlim 8.64e5 s looks safe from this wave |
| **bsg** | old run: not seen to 8.89e6 s. **C deck: cannot tell** | 4.92e6 s is long enough for slow growth to matter |

**Correction to c13:** "t9l62: no late growth" was wrong. Its hst KE falls because the convection fades, and that hides the growing wave.

## t9l62 and t9mlt
Runs: prod_c4_1124 (a000d803c, then d979d5268 from about 4e5 s); prod_mlt_1125 (d979d5268).
- **Where:** r = 1.7e12 - 2.1e12 cm, strongest near 1.9e12, with N^2 > 0 there (5e-10 to 2e-9 /s^2). **Wavelength: 8 cells.**

Second, independent check of t9l62 at r = 1.90e12 cm (verify2.py):

| t (s) | v_r rms (cm/s) | rms in 5-14 cells per wave | share of power | peak, cells per wave | within 15 deg of the axes (isotropic 0.33) |
|---|---|---|---|---|---|
| 7.99e5 | 5.4e4 | 3.8e3 | 0.005 | (outside the band) | 0.83 |
| 1.469e6 | 8.8e4 | 6.8e4 | 0.60 | 7.7 | 0.99 |
| 2.149e6 | 4.2e5 | 4.1e5 | 0.96 | 8.2 | 0.98 |
| 2.682e6 | 5.1e5 | 5.0e5 | 0.96 | 8.0 | 0.95 |

Radial KE in erg (band: 5-14 cells, r < 2.2e12 cm):

| t (s) | t9l62 band / whole run | t9mlt band / whole run |
|---|---|---|
| 1.08e6 | 2.0e40 / 8.4e43 | 1.4e40 / 7.9e42 |
| 1.51e6 | 2.7e41 / 7.0e43 | 1.8e41 / 7.6e42 |
| 2.05e6 | 4.0e42 / 5.6e43 | 4.2e42 / 1.2e43 |
| 2.48e6 | 1.27e43 / 5.0e43 | 1.54e43 / 2.3e43 |
| 2.68e6 | 1.17e43 / 4.4e43 | 1.37e43 / 2.1e43 |
| 3.63e6 | - | 2.3e42 / 1.05e43 |

- Amplitude growth 2.5e-6 to 4e-6 /s from 8e5 to 2.1e6 s; saturation near 2.5e6 s. At the end it holds about a quarter of t9l62's radial KE.
- C3 t9l62 stopped at 1.70e6 s, when the wave would be about 1 % of the KE.

## m35zams
prod_c1_1124 (95813cf85, d979d5268), lumr_1130 (e3b0d569c). The layer below the convection zone has N^2 > 0. At r < 5.1e11 cm the aligned signal is at most 2 cm/s and does not grow (second check at 5.1e11 cm: 0.74, 0.49, 0.40, 0.37 cm/s from 2.6e5 to 8.6e5 s). The convection has about 6e5 cm/s. At 5.2e11 - 5.35e11 cm real waves cover the band, so the limit there is only tens of cm/s.

## bsg
prod_c1_1124 (95813cf85) to 4.92e6 s, then wbptot_1129 to 8.89e6 s.
- At r = 1.4e12 - 1.9e12 cm the band has about 1e3 cm/s or less against 1.4e6 in the convection, with no growth from 2e6 to 8.9e6 s.
- **But the base was treated differently:** the old run averaged the gas over 2 x 2 cells below 2.435e12 cm (merge_lat_f = 2,1,2), which may suppress the wave. The C deck has a real coarse layer there (layer_f = 2:1:2).

## Does the face-velocity mechanism predict this?
Same linear model on each star's initial profile, nothing fitted:

| star | fastest predicted growth (1/s) | cells per wave | seen |
|---|---|---|---|
| m35mms | 4.3e-5 | 13-16 | yes, 11 cells |
| t9l62 | 1.3e-5 | 9-13 | yes, 8 cells, about 3x slower |
| m35zams | 5e-7, about neutral | 16 | no |
| bsg, 128 lateral cells (C deck base) | 2.0e-6 | 9.5-11 | no data |
| bsg, 256 lateral cells | 3.3e-6 | 13 | no data without averaging |

- **It sorts the three stars it can be tested on correctly.** With equal face velocities, all are damped at every wavelength tested.
- **bsg on the C deck:** 2e-6 /s over 4.92e6 s would be 10 e-folds. The model is 3x too fast for t9l62, so the real growth may be much smaller. A warning, not a forecast.

## Suggestions
1. ADVFACE on m35mms first, as planned. The same fix should matter for t9l62 and perhaps bsg.
2. Hold t9l62 together with m35mms. m35zams does not have to wait for this problem.
3. In every final run, keep hydro_w dumps and check the lateral v_r spectrum in the stable layers (bsg at about 2e6 s). The hst does not show the wave until late.

**Still open from 09cv:** the share of the flux the wave carries against time in these stars, and rho and T in W1E and W2. They follow.

**Files:** caltech_results/BASEGROW_1209/other_stars_{band,spectra,theory}.txt, other_stars_band.png, scripts/.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
