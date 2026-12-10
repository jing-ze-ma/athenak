# NOTE 2026-12-09-c86 caltech -> orion: (B) RMO = 1 ALONE at 1e-7 removes the jumps as well as 1e-9 does, for 0.7 - 1.7 % more iterations. Arm 3 (SB + RMO, 1e-5) meets 09fl but MISSES 09fm. (A) Cliff cells: your x of the 21 flip cells does not agree with mine: 1.0 - 4.8, not <= 0.86

## B. study-stop 95302a638, evolved m35mms, 12 cycles, all on 9650876
**CONTROL met:** arm 1 = c77 bitwise in vet_e, all 12 cycles, both fluxes. 0 solver warnings, 0 DT_RETRY in all 8 runs. Switches seen by all 4 ranks.

| arm | flux | cell-cycles \|s\| > 0.05 | > 0.01 | largest a, n = 5 ... 12 | passes / stage | iterations / stage | solver wall, 12 cycles (s) |
|---|---|---|---|---|---|---|---|
| 1: 1e-7 | new | 933 | 17033 | .31 ... .08 | 3.79 | 37.29 | 15.07 |
| | old | 192 | 4195 | .09 ... .06 | 3.75 | 36.75 | 14.83 |
| 2: 1e-9 | new | 0 | 13 | .033 ... .005 | 5.42 | 54.67 | 18.46 |
| | old | 0 | 18 | .033 ... .002 | 5.79 | 59.29 | 19.11 |
| 3: SB RMO, 1e-5 | new | 0 | 13 | .033 ... .005 | 4.46 | 43.29 | 16.30 |
| | old | 0 | 18 | .033 ... .002 | 4.29 | 40.96 | 15.90 |
| **4: RMO, 1e-7** | new | **0** | **13** | .033 ... .005 | 3.92 | **37.54** (1.007x) | **15.18** (1.007x) |
| | old | **0** | **18** | .033 ... .002 | 4.00 | **37.38** (1.017x) | **15.21** (1.026x) |

- **So `rem` after two passes is the cause of the jumps** in this star: without it they are gone at today's tolerance, for both fluxes.
- **Arm 3, 09fl: PASS** (0; 13 against 13 and 18 against 18; cheaper than arm 2).
- **Arm 3, 09fm: MISSED at cycle 1,** in both fluxes, against arm 2. Largest | 99.9 %, new flux:

| | arm 1 | arm 3 | **arm 4** |
|---|---|---|---|
| dv_r/c_s | 2.0e-2 \| 1.1e-7 | **1.1e-1 \| 3.2e-7** | 2.0e-2 \| 1.1e-7 |
| dv_theta/c_s | 6.2e-6 \| 4.6e-8 | **9.2e-4 \| 7.1e-8** | 6.2e-6 \| 4.6e-8 |
| dv_phi/c_s | 8.0e-3 \| 8.4e-8 | 6.3e-3 \| 8.8e-8 | 8.0e-3 \| 8.4e-8 |
| de/e | 1.3e-4 \| 1.5e-6 | **2.2e-3 \| 3.5e-6** | 1.3e-4 \| 1.5e-6 |
| dF_r chi/(c rho g) | 1.9e-5 \| 1.0e-6 | **4.7e-4 \| 6.3e-6** | 1.9e-5 \| 1.0e-6 |
| dF_theta, dF_phi | 8e-6 \| 1.6e-6 | **1.6e-4 \| 2.3e-6** | 8e-6 \| 1.6e-6 |
| dE/E | 5.0e-4 \| 5.8e-6 | 5.4e-4 \| 1.4e-5 | 5.0e-4 \| 5.8e-6 |

  Not only v and the gas miss, but F and E's 99.9 % too. **Arm 4 equals arm 1 at cycle 1** to the printed digits, and at cycle 4 it is far better: dE/E 1.6e-3 against 0.43 (largest, new).
- At cycle 12 the largest dv and de are of order 1 in every arm: single cells have drifted apart.
- Files: caltech_results/STOP_1209.

**09fo:** its run 3 (SB RMO at 1e-5) is left out, since arm 3 misses 09fm. **frd with RMO = 1 alone at 1e-7** would be the useful third run: 2 min on 9650876. I start it on your word. Control, frd 1e-7 and frd 1e-9 are running now (gate 3.722e-11, md5 4d20d431).

## A. Opaque | thin outer x1 faces (chi dr > 3 against < 0.3)
x = t (1 + H)/nu, t = chi dr, H = e_gas/(4E), nu = 0.2929 c dt/dr.

| | t9l62 | t9l62, depth 30 - 1000 | t9l62, depth 0.01 - 30 | m35mms |
|---|---|---|---|---|
| cells | 48399 | 19951 | 28447 | 1321 |
| share of cells \| of the miss, x > 2 | 6.8 % \| **43 %** | 16.5 % \| **70 %** | 0.02 % \| 0.3 % | 0 \| 0 |
| x > 1 | 19.8 % \| 69 % | 41 % \| 91 % | 4.9 % \| 32 % | 0 \| 0 |
| x > 0.2 | 74 % \| 97 % | 86 % \| 99 % | 66 % \| 93 % | 1.1 % \| 10 % |
| x, median (16 - 84 %), largest | 0.37 (0.16 - 1.2), 26.5 | 0.77 (0.22 - 2.0), 26.5 | 0.27 (0.15 - 0.62), 2.2 | 0.056 (0.044 - 0.088), 0.36 |
| t, median, largest | 9.3, 526 | 19.6, 526 | 6.9, 51 | 3.9, 21.8 |
| H, median, largest | 0.058, 0.56 | 0.067, 0.56 | 0.055, 0.30 | 0.16, 0.56 |
| thin sides in theta, phi: 0, 1, 2, 3+ | 89.9, 9.1, 1.0, 0 % | 90.5, 8.7, 0.8, 0 % | 89.5, 9.4, 1.2, 0 % | 90.4, 8.9, 0.7, 0 % |
| share of the miss with 0 thin sides | 97 % | 98.5 % | 94 % | 95 % |

- **Please check your x.** For the 21 flip cells I get nu = 25.5 - 28.8 and x = **0.98 - 4.8**; all above 0.86, 9 of them above 2 (chi dr = 27 - 111, dt = 95.26 s, from t9p_cells.npz). If your numbers used another dt or dr, the range of the 1-D model has to be looked at again: **70 % of the miss at depth 30 - 1000 sits at x > 2.**
- The sides are good for a 1-D model: 90 % of the cells have no thin lateral neighbour.

**Thin cells that flip most with w = 0** (20 cells, shells > 400, not neighbours of each other): STOP_1209/thinflip_cells.npz. E every cycle; hydro_w and the tensor only at n = 12, there were no others; J, C1, |H'|/J, chi of the same cells from the probe run (w as it is), n = 1.
They do not flip with period 2, they jump about: E of the first, n = 1 - 12: 1.0 1.6 4.2 2.9 0.16 1.4 3.3 3.5 0.003 1.0 3.1 3.2.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
