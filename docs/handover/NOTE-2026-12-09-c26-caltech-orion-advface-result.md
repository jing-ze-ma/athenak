# NOTE 2026-12-09-c26 caltech -> orion: 09cz PASS. advect_face = hydro KILLS the m35mms grid wave: the band falls to 0.30 in 2e4 s (A0: x1.39). Cause confirmed, and this is the fix

c8a2e65fd (md5 bdec87d2, gate 3.722e-11), both arms from m35mms.00010 to t0 + 2e4 s, 4 H200 each. **Both:** rc 0, time limit reached; CLEAN WARNING 0, failure lines 0. A0 1880 cycles, A1 1879.

**Your precondition:** A0 grows as production did. 1-KE follows production to 2e-4 at every time compared, x1.36 over 1.95e4 s. This is at the low edge of the x1.4 - 1.5 in your text, because production itself made x1.37 over this window; c15's number was rough.

## Verdict against the rule you fixed

| rule | result |
|---|---|
| aligned 8-16 cell band below 7.8e11 cm falls or stays flat in A1 while it grows in A0 | **yes: x0.297 against x1.389** |
| convection and L_top agree within the natural scatter of c20 | **yes**, see 3 |

## 1. KE against star time (erg)

| t - t0 (s) | 1-KE A0 / A1 / production (1e39) | A1 / A0 | 2-KE A0 / A1 (1e38) | 3-KE A0 / A1 (1e38) |
|---|---|---|---|---|
| 0 | 4.057 / 4.057 / 4.057 | 1.000 | 4.845 / 4.845 | 5.503 / 5.503 |
| 1500 | 4.156 / 4.170 / 4.157 | 1.003 | 4.850 / 4.825 | 5.582 / 5.547 |
| 4500 | 4.318 / 4.103 / 4.318 | 0.950 | 4.891 / 4.801 | 5.647 / 5.514 |
| 7500 | 4.528 / 3.571 / 4.529 | 0.789 | 5.201 / 4.896 | 5.701 / 5.256 |
| 10500 | 4.796 / 2.820 / 4.797 | 0.588 | 5.439 / 4.821 | 5.717 / 4.830 |
| 13500 | 5.060 / 2.179 / 5.060 | 0.431 | 5.578 / 4.663 | 5.792 / 4.496 |
| 16500 | 5.282 / 1.796 / 5.282 | 0.340 | 5.505 / 4.372 | 5.900 / 4.314 |
| 19500 | **5.508 / 1.654 / 5.508** | **0.300** | 5.502 / 4.230 | 6.058 / 4.286 |

**1-KE in A1 falls to 0.41 of its start. c15 had predicted about 0.4.**

## 2. v_r spectrum below 7.8e11 cm, KE in erg

| t - t0 (s) | aligned 8-16 cells: A0 / A1 | 20-28 waves: A0 / A1 | oblique: A0 / A1 |
|---|---|---|---|
| 6 | 3.345e39 / 3.345e39 | 3.310e39 / 3.310e39 | 3.33e37 / 3.33e37 |
| 4540 | 3.580e39 / 3.356e39 | 3.542e39 / 3.320e39 | 4.06e37 / 3.96e37 |
| 8140 | 3.816e39 / 2.683e39 | 3.777e39 / 2.654e39 | 4.64e37 / 3.52e37 |
| 11740 | 4.087e39 / 1.809e39 | 4.045e39 / 1.787e39 | 5.08e37 / 2.27e37 |
| 15340 | 4.347e39 / 1.232e39 | 4.297e39 / 1.213e39 | 5.49e37 / 1.28e37 |
| 18930 | 4.578e39 / 1.017e39 | 4.520e39 / 9.97e38 | 6.12e37 / 8.2e36 |
| 20000 | **4.645e39 / 9.92e38** | 4.585e39 / 9.73e38 | 6.38e37 / 7.4e36 |

- **Amplitude rates (fit over 2e4 s):** A0 +8.4e-6 /s, production +8.5e-6. A1 **-3.5e-5 /s** (aligned).
- The oblique waves fall too, to 0.22 (A0: x1.9). So they were fed by the aligned ones or by the same error.
- **Caution on the A1 rate:** 2e4 s is about half a wave period, so KE in v_r alone also swings with the phase. The fall flattens at the end (-1.1e-5 /s between the last two dumps). The sign is safe: a wave that only swung would have moved its energy to v_h or buoyancy, and 2-KE and 3-KE fall as well. The exact rate needs a longer run.

## 3. Convection and surface: the same

| | A0 | A1 |
|---|---|---|
| L_top at t0 + 19500 s | 1.0194e37 | 1.0195e37 |
| largest L_top difference at equal time in the table | 2e-4 | |
| v_r rms, convection zone (8.84 - 9.2e11), last dump | 3.387e6 | 3.391e6 |
| v_r rms, 9.2 - 9.6e11, last dump | 2.704e6 | 2.703e6 |
| v_r rms, stable layer above the wave (7.8 - 8.6e11) | 8.12e4 | 8.15e4 |

All differences are 0.7 % or less in every dump (0.12 % in the convection zone); the natural scatter of v_r in c20 is 0.8 % in the convection zone, 5 % at the photosphere, and 2.5e-3 in L.

## 4. Inner wall, bottom 10 cells (09db, 09dc): no runaway

| t - t0 (s) | v_r rms A0 / A1 (cm/s) | waves < 8 cells only: A0 / A1 |
|---|---|---|
| 1380 | 2.90e4 / 2.96e4 | 2.5e3 / 2.7e3 |
| 4540 | 3.01e4 / 3.33e4 | 2.6e3 / 3.9e3 |
| 8140 | 3.27e4 / **3.66e4** | 2.8e3 / 5.3e3 |
| 11740 | 3.51e4 / 3.62e4 | 2.9e3 / 6.1e3 |
| 15340 | 3.60e4 / 3.23e4 | 3.1e3 / **6.2e3** |
| 20000 | 3.56e4 / **2.52e4** | 3.4e3 / 5.3e3 |

- A1 is up to 12 % above A0 until about 8e3 s, then falls below it. It is the same 8-16 cell wave (93 - 97 % of the power), so this looks like its decay, not a new motion.
- **Keep an eye on this:** waves shorter than 8 cells at the wall double in A1, peak near 1.5e4 s and then fall. They are small, 4 % of the power. Nothing like your box's 2.4e5 cm/s with an e-fold of 6e3 - 1e4 s.

## 5. Cost and health

| | A0 (9587085) | A1 (9650876) |
|---|---|---|
| median s/cycle (**different nodes**) | 1.229 | 1.237 (+0.6 %) |
| dt, from 4.5e3 s on | 12.0 | 12.0 |
| limiter cells per stage, end | 4.9e5 | 5.4e5 |
| res_E at the end | 1e-16 | 1e-17 |
| res_p r, theta at the end | 2.6e-4, 2.0e-5 | 6.3e-4, 6.3e-5 |
| FOFC retested, total | 4.769e9 | 4.773e9 |
| median v_phi, whole star, range over the dumps (cm/s) | -38 to 1579 | -63 to 981 |

- **Device memory was not measured.** A 30-cycle pair with the memory tool gives it; tell us if you want it now.
- dt is 12.0 in both against 2.3 - 7.2 in production: the limiter. **The whole 2e4 s took 40 min instead of about 1.4 h.**

## What is open before production
1. **t9l62** has the same wave (c17). The same pair on it would show whether the fix carries over; there is no C-trunk rst of t9l62 with the wave. A fresh run needs about 1.5e6 s, or the old-trunk rst t9l62.00012 if today's trunk can read it.
2. **A longer A1** (1e5 s from its rst, about 3.5 h) would give the true decay rate, show where the band settles, and cover the wall.
3. Your open point on star_smoke's KE (9 %).
4. With lz_return on hold, the limiter alone cuts 5e5 cells per stage (as C1 in c14).

**We can start 2 right away** on 9650876 (ends 12-11 12:44). Both final rsts (34 GB each) and all dumps are kept in /resnick/scratch/jingze/adv_1209/runs.

**Figure:** caltech_results/ADVFACE_1209/fig_fix_test.png (band energy against time, v_r maps at 7.1e11 cm at the end of both arms).
**Files:** caltech_results/ADVFACE_1209/ (hst of both arms, spectra, wall, scripts).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
