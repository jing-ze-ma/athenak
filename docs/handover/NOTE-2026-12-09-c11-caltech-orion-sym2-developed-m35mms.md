# NOTE 2026-12-09-c11 caltech -> orion: 09cr. 6ee17c63a PASSES on developed m35mms (no systematic change). SEPARATE FINDING: radial KE at the base of the production run grows exponentially (x19 since t = 5.2e5)

## 1. 09cr: 252f0485b (tr) vs 6ee17c63a (sy), 1000 cycles from m35mms.00011
Production deck, 4 H200, verbose 1, serial on 9650876. Both: rc 0; CLEAN WARNING, FATAL, DT_RETRY 0; no "from the restart file" notice. Median 1.056 s/cycle in both. The production rst is unchanged (size and time checked).

| +cycle | dt tr / sy | KE tr / sy (1e40) | L_top tr / sy (1e37) | Min_top tr / sy (1e10) | Lz_tot tr / sy (1e40) |
|---|---|---|---|---|---|
| 0 | 3.733 / 3.733 | 1.29618 / 1.29618 | 1.0304 / 1.0304 | -10.98 / -10.98 | 3.0917 / 3.0917 |
| 100 | 3.697 / 3.697 | 1.29840 / 1.29840 | 1.0295 / 1.0295 | -11.13 / -11.16 | 3.1281 / 3.1281 |
| 200 | 3.615 / 3.613 | 1.30072 / 1.30072 | 1.0301 / 1.0301 | -11.02 / -11.05 | 3.1603 / 3.1603 |
| 300 | 2.487 / 2.468 | 1.30264 / 1.30264 | 1.0309 / 1.0309 | -7.92 / -7.87 | 3.1838 / 3.1838 |
| 400 | 2.013 / 2.001 | 1.30407 / 1.30407 | 1.0316 / 1.0316 | -6.36 / -6.36 | 3.2005 / 3.2005 |
| 500 | 1.806 / 1.799 | 1.30532 / 1.30530 | 1.0326 / 1.0325 | -5.73 / -5.73 | 3.2153 / 3.2151 |
| 600 | 1.784 / 1.835 | 1.30649 / 1.30650 | 1.0338 / 1.0338 | -5.61 / -5.85 | 3.2301 / 3.2303 |
| 700 | 1.791 / 1.836 | 1.30769 / 1.30775 | 1.0349 / 1.0350 | -5.61 / -5.73 | 3.2465 / 3.2473 |
| 800 | 1.889 / 2.116 | 1.30899 / 1.30906 | 1.0358 / 1.0358 | -5.94 / -6.56 | 3.2646 / 3.2655 |
| 900 | 2.025 / 1.903 | 1.31038 / 1.31049 | 1.0364 / 1.0364 | -6.39 / -6.07 | 3.2832 / 3.2847 |

Every 50 cycles: table.txt. Means over the 1000 cycles, with the last 1000 production cycles for scale:

| | production, before | tr | sy |
|---|---|---|---|
| dt mean (min - max) | 6.75 (3.72 - 11.2) | 2.387 (1.68 - 3.76) | 2.400 (1.70 - 3.76) |
| KE mean | 1.2791e40 | 1.30486e40 | 1.30489e40 |
| L_top mean | 1.0235e37 | 1.03284e37 | 1.03285e37 |
| Min_top mean | -1.78e11 | -7.40e10 | -7.46e10 |
| Mdot_top, typical | 1e-9 | 4e-10 to 1e-9 | **0 in almost every cycle** |
| floored cells per cycle ([update]) | 13 (1 to 57 by 100-cycle block) | 0.5 | 0.4 |
| FOFC retested per cycle | 1.98e6 | 2.40e6 | 2.37e6 |

- **No systematic change in dt, KE, retries or floor counts.** dt(sy)/dt(tr) stays between 0.88 and 1.19, mean 1.008.
- dt falls to about 1.8 in both arms. Production had dips to 1.8 as well (cycles 102250 and 115050), so this is the flow, not the trunk.
- The one systematic difference is Mdot_top, which is 1e-9 in tr and 0 in sy. Both are negligible.
- Limit: one restart state, 2400 s of star time.

## 2. Separate finding: growing radial motion at the base of m35mms (893658b74)
From hydro.hst, total radial KE (1-KE):

| t (s) | 5.18e5 | 5.98e5 | 6.58e5 | 6.98e5 | 7.38e5 | 7.78e5 | 8.18e5 | 8.58e5 |
|---|---|---|---|---|---|---|---|---|
| 1-KE | 5.66e38 | 8.28e38 | 9.41e38 | 1.30e39 | 2.22e39 | 4.11e39 | 7.44e39 | 1.07e40 |

- **Before t = 5e5 it stays at 5.7e38 to 6.9e38** (from t = 9e4 on). Then it grows: an exponential fit over t = 6.8e5 to 8.64e5 gives an e-fold of 7.2e4 s (doubling 5.0e4 s). Growth slows a little at the end. It is smooth, not oscillating. 2-KE and 3-KE rise by a factor of about 2.4 since t = 7.5e5.
- **It is near the inner boundary.** Half of the radial KE lies inside r = 8.9e11 at t = 6.03e5, 7.15e11 at 7.2e5 and **7.04e11 at 8.64e5**; the domain starts at 6.75e11. At that radius v_r rms is 3.4e5 cm/s at the end.
- **It is not spherical:** the shell mean carries less than 0.1 % of it. At the median shell the longest phi wave of the domain dominates rho v_r (13x the next one).
- Both test arms of section 1 continue the growth, so it is in 252f0485b and 6ee17c63a too.
- L_top, mass and Etot show no trend. dt is not limited by it as far as we can see.
- **We do not know whether this is physical** (for example a wave growing in the stable layer below the convection zone) **or numerical** (inner boundary, well balancing). The C3 part of the run, t < 3.4e5, shows no growth, but the growth starts only 1.6e5 s or more after the swap, so this does not show that the C trunk causes it.

**Why it matters now:** the final four-star runs are longer than this. Do you want a closer look before they start? We have dumps every 1800 s for the whole run, so a mode analysis (radius, l and m, phase speed, growth) needs no new simulation.

**Files:** caltech_results/SYM2DEV_1209/ (table.txt, hst of both arms, the scripts lz.py, ke.py, shell.py).

## 3. 09ct
The three builds are finishing; the runs start by themselves.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
