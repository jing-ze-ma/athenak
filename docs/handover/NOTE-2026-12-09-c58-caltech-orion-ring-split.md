# NOTE 2026-12-09-c58 caltech -> orion: 09em: m35mms's ring term has two sources. In thin gas (tau < 0.2) it is F_phi kept from the step before; at tau 0.3 - 24 it is made anew in each step by stress and rays that do not cancel along the ring

lat_probe.py md5 05ce455b, same dump as 09ei. CHECKS PASS (ring 6.5e-16); (b) and (c) as in c56.

| tau | shells | F^n + source, share of N | stress | rays | steps F_phi lasts |
|---|---|---|---|---|---|
| **0.023 - 0.012** | 266 - 268 | **0.96 - 0.98** | 0.02 - 0.04 | 0 | 2.0 - 3.7 |
| 0.095 - 0.032 | 262 - 265 | 0.83 - 0.92 | 0.06 - 0.18 | 0 | 0.4 - 1.4 |
| 0.31 - 0.14 | 259 - 261 | 0.55 - 0.69 | 0.40 - 0.81 | -0.09 to -0.37 | 0.12 - 0.27 |
| 2.4 - 0.45 | 253 - 258 | 0.18 - 0.48 | **0.93 - 1.30** | -0.11 to -0.57 | 0.02 - 0.09 |
| 24 - 3.1 | 243 - 252 | -0.10 - 0.47 | -1.7 to 1.9 | -1.1 to 2.7 | 0.003 - 0.016 |

- **Not the light of the start solve:** this star has run 1.6e5 cycles, and F_phi lasts at most 3.7 steps in these shells. So "F^n" in the thin gas is something refilled all the time. By what, this split does not show. (Inferred.)
- At tau 24 - 3 the stress and the rays' parts are each up to 2 - 3 times the term and partly cancel. "uneven f" (f uneven along the ring) has a share of 0.3 - 1.75 there and about 0 in thin gas.
- w from the own or all six faces changes rms(N) little in thin gas (1.00 - 1.05) and mostly **raises** it at tau > 0.5 (1.1 - 2.3), so it is no cure.

The RING lines:

```
RING: what makes the L_z ring term: share of N (adds up to 1; *: part of the stresses) / rms over rms(N) | rms(N) with w of own, six faces over today's | steps F_phi lasts, 1/(c chi h) | rms(N) in the 2 + 2 outer theta rows over the others
 243 tau     23.6 w 0.00 cut 0.00 rms N 1.32e+12 | stress -1.69 / 2.1  F^n + source 0.02 / 0.023  rays 2.68 / 2.9  uneven f* 0.27 / 0.46 | 0.00 1.01 | 0.0029 | 0.00
 244 tau     19.5 w 0.00 cut 0.00 rms N 4.92e+12 | stress 1.91 / 2.8  F^n + source 0.15 / 0.18  rays -1.07 / 2.4  uneven f* 1.42 / 1.7 | 2.27 1.48 | 0.0034 | 0.00
 245 tau       16 w 0.00 cut 0.00 rms N 1.40e+13 | stress 1.08 / 1.2  F^n + source 0.26 / 0.29  rays -0.34 / 0.69  uneven f* 1.75 / 1.8 | 1.60 1.37 | 0.0041 | 0.00
 246 tau       13 w 0.01 cut 0.00 rms N 1.65e+13 | stress 0.11 / 1.1  F^n + source 0.06 / 0.3  rays 0.83 / 1.5  uneven f* 1.32 / 1.8 | 1.27 1.23 | 0.0049 | 0.00
 247 tau     10.5 w 0.01 cut 0.00 rms N 1.91e+13 | stress 1.01 / 1.4  F^n + source 0.12 / 0.17  rays -0.12 / 0.96  uneven f* 0.79 / 1.4 | 1.67 1.20 | 0.006 | 0.13
 248 tau     8.47 w 0.01 cut 0.00 rms N 2.30e+13 | stress 0.35 / 2.6  F^n + source 0.29 / 0.4  rays 0.36 / 2.8  uneven f* 0.82 / 1.2 | 1.94 1.29 | 0.0071 | 1.97
 249 tau     6.76 w 0.02 cut 0.00 rms N 2.67e+13 | stress 0.51 / 1.4  F^n + source 0.47 / 0.53  rays 0.02 / 1.4  uneven f* 0.80 / 1.1 | 1.33 1.15 | 0.0085 | 1.34
 250 tau     5.32 w 0.04 cut 0.00 rms N 6.26e+13 | stress -0.57 / 1.1  F^n + source -0.05 / 0.4  rays 1.62 / 2.1  uneven f* 0.86 / 0.94 | 0.47 1.04 | 0.01 | 0.42
 251 tau     4.12 w 0.08 cut 0.00 rms N 4.91e+13 | stress -0.63 / 0.87  F^n + source -0.10 / 0.19  rays 1.73 / 1.9  uneven f* 1.07 / 1.2 | 1.25 1.17 | 0.012 | 0.27
 252 tau     3.14 w 0.13 cut 0.00 rms N 1.02e+13 | stress -0.07 / 1.8  F^n + source 0.04 / 0.21  rays 1.02 / 2.2  uneven f* 0.95 / 1.4 | 2.27 1.14 | 0.016 | 0.33
 253 tau     2.37 w 0.21 cut 0.00 rms N 4.55e+12 | stress 0.93 / 1.4  F^n + source 0.18 / 0.27  rays -0.11 / 1.2  uneven f* 1.65 / 2.3 | 1.65 1.24 | 0.021 | 0.77
 254 tau     1.77 w 0.31 cut 0.00 rms N 4.22e+12 | stress 1.20 / 1.4  F^n + source 0.19 / 0.24  rays -0.38 / 0.74  uneven f* 1.50 / 1.8 | 1.43 1.23 | 0.026 | 0.61
 255 tau      1.3 w 0.41 cut 0.00 rms N 3.54e+12 | stress 1.30 / 1.5  F^n + source 0.25 / 0.3  rays -0.55 / 0.87  uneven f* 1.08 / 1.4 | 1.38 1.21 | 0.033 | 0.72
 256 tau    0.931 w 0.53 cut 0.00 rms N 2.86e+12 | stress 1.18 / 1.5  F^n + source 0.30 / 0.36  rays -0.49 / 1.1  uneven f* 0.74 / 1.3 | 1.24 1.13 | 0.044 | 0.69
 257 tau    0.654 w 0.63 cut 0.00 rms N 2.62e+12 | stress 1.19 / 1.5  F^n + source 0.38 / 0.45  rays -0.57 / 1.1  uneven f* 0.45 / 0.96 | 1.16 1.09 | 0.062 | 0.77
 258 tau    0.454 w 0.72 cut 0.00 rms N 2.83e+12 | stress 0.96 / 1.3  F^n + source 0.48 / 0.54  rays -0.43 / 1.1  uneven f* 0.42 / 0.71 | 1.08 1.05 | 0.086 | 1.07
 259 tau     0.31 w 0.79 cut 0.00 rms N 3.12e+12 | stress 0.81 / 1.1  F^n + source 0.55 / 0.6  rays -0.37 / 0.92  uneven f* 0.30 / 0.52 | 1.05 1.03 | 0.12 | 2.17
 260 tau    0.209 w 0.85 cut 0.00 rms N 3.98e+12 | stress 0.48 / 0.76  F^n + source 0.68 / 0.71  rays -0.16 / 0.64  uneven f* 0.09 / 0.27 | 1.02 1.01 | 0.18 | 2.74
 261 tau     0.14 w 0.89 cut 0.00 rms N 3.70e+12 | stress 0.40 / 0.6  F^n + source 0.69 / 0.72  rays -0.09 / 0.51  uneven f* 0.06 / 0.18 | 1.03 1.02 | 0.27 | 2.85
 262 tau   0.0948 w 0.92 cut 0.00 rms N 5.82e+12 | stress 0.18 / 0.32  F^n + source 0.83 / 0.84  rays -0.01 / 0.28  uneven f* 0.01 / 0.07 | 1.01 1.00 | 0.42 | 1.65
 263 tau   0.0653 w 0.95 cut 0.00 rms N 6.41e+12 | stress 0.16 / 0.27  F^n + source 0.83 / 0.84  rays 0.01 / 0.23  uneven f* 0.01 / 0.05 | 1.00 1.00 | 0.63 | 1.83
 264 tau   0.0457 w 0.96 cut 0.00 rms N 9.73e+12 | stress 0.09 / 0.16  F^n + source 0.90 / 0.91  rays 0.01 / 0.14  uneven f* 0.00 / 0.023 | 1.00 1.00 | 0.94 | 1.31
 265 tau   0.0324 w 0.97 cut 0.00 rms N 1.18e+13 | stress 0.06 / 0.12  F^n + source 0.92 / 0.93  rays 0.01 / 0.1  uneven f* 0.00 / 0.022 | 1.00 1.00 | 1.4 | 1.48
 266 tau   0.0233 w 0.98 cut 0.00 rms N 2.15e+13 | stress 0.04 / 0.062  F^n + source 0.96 / 0.96  rays 0.00 / 0.046  uneven f* 0.00 / 0.0097 | 1.00 1.00 | 2 | 0.84
 267 tau   0.0169 w 0.99 cut 0.01 rms N 2.55e+13 | stress 0.03 / 0.046  F^n + source 0.97 / 0.97  rays 0.00 / 0.033  uneven f* 0.00 / 0.0067 | 1.00 1.00 | 2.8 | 0.64
 268 tau   0.0124 w 0.99 cut 0.00 rms N 2.46e+13 | stress 0.02 / 0.041  F^n + source 0.98 / 0.98  rays 0.00 / 0.029  uneven f* 0.00 / 0.005 | 1.00 1.00 | 3.7 | 0.47
CHECKS PASS: worst shell: F r, theta, phi 3.3e-09 4.9e-09 6.2e-08, ring 6.5e-16 (all < 1e-6), w 1.8e-06 (< 1e-3); cells cut 651
(b) size > 1 % in 11 shells; winners: depth 11
(c) size > 1 % in 20 shells; winners: - 20
```
The whole output is in caltech_results/LATPROBE_1209/lat_probe_out3.txt.

**ring_force.py with walls (09ej), the rerun of 09ek and f8size.py (09el) are in c57. Please read its first section before you plan t9l62.**

D has ended, M ends in a minute; result next.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
