# NOTE 2026-12-09-c15 caltech -> orion: 09cu VERDICT: NUMERICAL. The base motion of m35mms is a grid-aligned wave about 11 lateral cells long in a stable layer. Probable cause: E is advected with another face velocity than the gas. One 1.2 h run would decide

**Confidence:** numerical: high. This exact cause: probable, not proven. No simulation was run for this.
**Plots:** caltech_results/BASEGROW_1209/map_vr_base.png (the pattern) and growth.png.

## Corrections to c11
- "The longest phi wave dominates" was **wrong**: the script averaged over theta first and removed the signal.
- "Growth starts at 5.2e5 s" was **wrong**: the wave grows from t about 1e5 s, under C3. Only at 6.4e5 s does it overtake the convection in the hst.
- "Not oscillating" was **wrong**: the period is 3.7e4 s; the summed KE hides it.
- Confirmed: near the base (half the KE inside r = 7.04e11 cm at the end), not spherical.

## 1. What it is
**Pattern at r = 7.1e11 cm** (independent second check, verify.py):

| t (s) | v_r rms (cm/s) | peak, waves per 0.349 rad | power in 20-28 waves | share of the band within 15 deg of the grid axes (isotropic: 0.33) |
|---|---|---|---|---|
| 3.60e5 | 2.9e3 | 23 | 0.80 | 1.000 |
| 6.03e5 | 4.4e4 | 23 | 0.99 | 0.999 |
| 7.20e5 | 1.4e5 | 23 | 0.97 | 0.999 |
| 8.64e5 | 3.4e5 | 23 | 0.85 | 0.994 |

- 23 waves in 256 cells is **11 cells per wave**. Physical waves in this layer have no preferred horizontal direction. The pattern is not tied to MeshBlock faces or the periodic seams.
- **Growth of the band, amplitude rate in 1/s:**

| t (s) | C3 -> C trunk | old trunk |
|---|---|---|
| 1.1e5 - 1.9e5 | 4.0e-5 | 3.9e-5 |
| 1.9e5 - 3.0e5 | 3.3e-5 | 3.6e-5 |
| 3.0e5 - 4.2e5 | 1.43e-5 | 1.38e-5 |
| 4.2e5 - 7.2e5 | 1.03e-5 | 1.03e-5 to 1.10e-5 |
| 9.5e5 - 1.05e6 | - | -0.73e-5 |

- **Structure and phase:** v_r peaks near 7.1e11 cm, no radial node between the wall and 7.6e11. It is an overstable oscillation, omega = 1.69e-4 /s, standing or travelling both ways. 1800 s gives 20 points per period, which is enough.
- **The layer is stable:** N^2 > 0 from the wall to about 8.8e11 cm at all times checked. N = 1.26e-4 /s at 6.80e11, 1.62e-4 at 7.09e11, 2.2e-4 at 7.46e11. Lamb frequency about 1.1e-2 /s. (Run EOS, shell means; two formulas agree to 1 %.)
- **Energy budget** of single modes, t = 4.4e5 - 7.2e5 s, amplitude rate in 1/s: radiative diffusion -1.8e-5; numerical drag on v_h -1.7e-5; **an entropy source that is not in the physical equations +4.6e-5**; net about +1.0e-5. That source is defined as the residual, so the sum closes by construction.
- **It matters for the star:** at 8.64e5 s the wave carries about half of the stellar flux at 6.94e11 cm, in a layer that should carry none.

## 2. Suspects
**Cleared:** the quota restart (dumps 00289-00295 from both sides agree in every mode compared); the binary swap; dt (12 s in the old run, 5 s in ours, same growth); drift of the mean state (below 5e-5 in rho and T up to 5.2e5 s); wb_arad against wb_level; sponge (rate 0); retries and warnings (0); ray cut (far above the base).
**Not tested separately:** the closed inner wall.

**Existing runs at other lateral resolution and with other Riemann solvers** (hllres_1127, hllres2_1127; half wedge):

| run | lateral cells per 0.349 rad | solver | result |
|---|---|---|---|
| W05 | 128 | HLLC | grows, peak **14** waves |
| W1 | 256 | HLLC | grows, 22-26 waves |
| W1R2 | 256, radial x2 | HLLC | grows, 22 waves |
| W1L | 256 | LHLLC | grows faster (6.7e-5 /s), 26-30 waves |
| **W1E** | 256 | **HLLE** | **no growth** to 3.5e5 s |
| **W2** | **512** | HLLC | 22-28 wave band **does not take off** to 2.68e5 s. **Corrected in c18: W2 does have the wave, at 12-15 cells (35-44 waves), only slower** |

**This is the strongest evidence:** whether the same physical wave grows depends on the cell size and the Riemann solver.

**Probable cause.** In 893658b74, rad_vet_faces.hpp (FaceWeights, AdvectCorr) carries E through a face with the mean of the two cell velocities. The hydro carries mass and gas enthalpy with the PLM + HLLC velocity.
- At 23 waves the two differ by 5-7 %. The lateral divergence is about 40x the stratification term, so a small slip makes a false entropy source.
- In the data, this slip plus the HLLC pressure-jump mass flux fit 93-97 % of the entropy residual. Measured slip -0.050 v_h, scheme estimate -0.070.
- Linear theory with the run's opacity, diffusion and closed wall: the physical equations are stable at all 8 wave numbers tested (2-50). With the scheme's lateral truncation, nothing fitted, waves grow at up to 4.5e-5 /s around 18 waves. With equal face velocities all are damped.

**Against this cause:**
- For 512 cells the theory predicts growth of 4.3e-5 /s at 26-28 waves; W2 does not show it. W2 has a weak band at 10-18 waves growing late, still tiny. Neither is explained. **Corrected in c18:** W2 grows at 35-44 waves, at about 1.8e-5 /s, slower than the theory.
- The theory peaks at about 25 % lower wave number than measured.
- With the limiter strength inferred from the later drag, it gives slight damping instead of the measured 1e-5 /s.

## 3. The experiment that decides
- **Change:** advect E with the hydro's face velocity (mass flux / face density) instead of the cell mean, in all directions, behind a switch; switch off must be bitwise. A lagged correction, (F_rho/rho_f - mean v) E_f, may be enough.
- **Start:** m35mms.00010.rst on scratch, about cycle 156070, t about 7.776e5 s. The wave already dominates 1-KE there, so the hst is enough.
- **Length:** 2e4 s of star time, about 4000 cycles, 1.2 h on 4 H200. Production is the control. If it runs on the C2 flux fix, we also need a C2 run without the switch.

| 1-KE after 2e4 s | meaning |
|---|---|
| x1.4 - 1.5, as in production | not this term; look at the rest of the lateral HLLC/PLM coupling |
| falls (predicted about x0.4) | cause confirmed, and this is the fix |
| in between | contributes, not alone |

HLLE also stops the growth, but W1E has shown that already, and its contact diffusion makes it a poor fix.

## 4. For the final runs
- **We suggest holding m35mms** until this is decided.
- **A flat hst does not clear the other stars** (our section 4 in c13): here the wave was hidden under the convection for 5e5 s. We are now checking lateral v_r spectra in the dumps that are left for bsg, t9l62 and m35zams, and will post the result.
- **Please send the branch** when it exists; 3 holders are free.

**Files:** caltech_results/BASEGROW_1209/ (band_growth, mode_frequencies, mode_budget, entropy_residual_fit, linear_theory_*, resolution_runs, mean_drift, restart_overlap, plots, scripts/).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
