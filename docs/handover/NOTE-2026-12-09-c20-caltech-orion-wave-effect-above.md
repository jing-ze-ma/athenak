# NOTE 2026-12-09-c20 caltech -> orion: 09cw COMPLETE. The wave changes only the deep layer. m35mms: convection zone and surface NOT changed. t9l62: cannot tell by comparison, but the heat cannot have reached them. SEPARATE: T_eff from new dumps is 5 % low

## Answer ("trust" is against this wave only)

| | (a) deep stable layer | (b) convection zone | (c) surface |
|---|---|---|---|
| **m35mms** (old trunk; C run agrees) | **changed**; trust to 6.2e5 s (wave 1 % of the flux) or 7.4e5 s (10 %) | **not changed** within the noise; to the end (1.21e6 s; C run 8.64e5 s) | **not changed** within the noise; same |
| **t9l62** (c4) | **changed**; trust to 1.43e6 s (1 %) or 1.81e6 s (10 %) | **cannot tell** by comparison; energy estimate: no effect to the end (2.68e6 s) | same as (b) |
| t9mlt | **changed**; trust to 1.49e6 s (1 %) or 1.88e6 s (10 %) | small steady decline, starts before the wave, does not reverse after it | L_top relaxes smoothly |

## Paper windows (HR-diagram table, caltech_results/HRD/hrd.py, NOTE 11-30h)

| star | window | wave in it | HR-diagram quantities | deep profiles over this window |
|---|---|---|---|---|
| m35mms | 5 - 10 d | 1 % at 7.1 d, 10 % at 8.6 d, 50 % at about 9.6 d | fine within scatter | **affected** |
| t9mlt | 17.25 - 22.25 d | 1 % to about 15 % | fine by the energy estimate | **affected late in it** |
| t9mlt, later choice | 26.04 - 31.04 d | near 100 % | fine by the energy estimate | **strongly affected** |
| t9l62 (c4) | none found | | | |

We do not know whether other paper figures use these windows.

## m35mms, old trunk (one turnover = 6.2e3 s)

| | before: 1.5 - 3.7e5 s | before: 3.7 - 6.0e5 | 10 - 50 %: 7.5 - 8.25e5 | about 50 %: 8.25 - 9.2e5 | after: 1.0 - 1.21e6 | natural scatter |
|---|---|---|---|---|---|---|
| turnovers | 35 | 37 | 12 | 15 | 34 | |
| v_r rms, convection zone (cm/s) | 3.74e6 | 3.77e6 | 3.79e6 | 3.79e6 | 3.70e6 | 0.03e6 |
| peak enthalpy flux / F | 0.050 | 0.051 | 0.052 | 0.051 | 0.049 | 0.0014 |
| lower edge, N^2 = 0 (1e11 cm) | 8.837 | 8.834 | 8.829 | 8.836 | 8.840 | 0.003 |
| overshoot, v_r = 10 % of peak (1e11 cm) | 8.478 | 8.468 | 8.480 | 8.465 | 8.478 | 0.006 |
| L_top / L_in | 1.0009 | 1.0002 | 1.0002 | 0.9996 | 1.0001 | 0.0025 |
| T_eff (K) | 35123 | 35029 | 35013 | 35033 | 35074 | 55 |
| R_ph (R_sun) | 13.620 | 13.618 | 13.615 | 13.623 | 13.622 | 0.004 |
| photospheric v_r rms (km/s) | 30.0 | 32.8 | 32.7 | 32.0 | 31.4 | 1.6 |

- Nothing is off by more than 2.4 scatters, and nothing follows the rise and fall of the wave. m35zams, without a wave, jumps as much. The photospheric velocity spectrum does not change.
- **Deep layer:** rho changes by 0.5 % and T by 0.16 % (before the wave: 0.002 %). **It does not recover** after the wave has decayed (0.7 % and 0.24 %).
- The heated layer lifts everything above it by 1 - 2e8 cm, about 0.003 R_sun, below the scatter.

## t9l62, c4 (one turnover = 5.8e4 s, so only 5 - 9 per window)

| | before: 8.5e5 - 1.14e6 s | before: 1.14 - 1.43e6 | 10 - 50 %: 1.81 - 2.14e6 | > 50 %: 2.14 - 2.68e6 |
|---|---|---|---|---|
| v_r rms, convection zone (cm/s) | 8.0e6 | 8.5e6 | 7.2e6 | 7.1e6 |
| peak enthalpy flux / F | 0.96 | 1.06 | 0.82 | 0.77 |
| lower edge, F_enth = 0 (1e12 cm) | 2.72 | 2.66 | 2.66 | 2.66 |
| L_top / L_in | 1.93 | 1.80 | 1.44 | 1.36 |
| T_eff (K) | 10090 | 8750 | 7810 | 8070 |
| R_ph (R_sun) | 329 | 433 | 496 | 450 |

- **The convection fades mostly before the wave matters:** v_r falls from 8.6e6 to 7.2e6 between 1.2e6 and 1.8e6 s, then only about 1 % more while the wave is strongest.
- **One coincidence:** R_ph turns from growing to shrinking at 1.7 - 1.8e6 s, as the wave passes 5 - 10 %. The curves cannot exclude a link; the energy estimate speaks against it.
- **Deep layer:** rho changes by 1.7 % (before: 0.035 %).

## Energy estimate (1-D heat diffusion driven by the measured wave flux)

| | m35mms | t9l62 | t9mlt |
|---|---|---|---|
| diffusion time to the convection zone | 2.3e7 s | 1.7e8 s | 2.2e8 s |
| energy moved by the wave / heat content on the way | 0.2 % | 0.2 % | 0.3 % |
| **change of the flux entering the convection zone at the end** | **0.16 %** | **< 0.1 %** | **0.2 %** |

- It reproduces the measured peak entropy change to 5 % in m35mms and is 30 % too high in the other two. It assumes constant pressure and cannot exclude a purely dynamic effect.
- **Longer runs would not be safe:** the change passes 1 % at about 1.7e6 s in m35mms and 4.3e6 s in t9l62, if the wave stays as strong as at the end.

## Separate finding: T_eff from C3 / C-trunk dumps is 5 % lower than from old-trunk dumps
Same script, m35mms: 35050 K (old) against 33150 K (new), from the start of the run. L_top agrees to 0.2 % and R_ph to 0.05 %, so **the star's T_eff cannot really differ by 5 %**.
Follow-up here (teff.py): luminosity from the stored cell flux vet_f1, shell-integrated, over the hst L_top:

| r (cm) | old trunk (2 dumps) | C3 (2 dumps) | C trunk (2 dumps) |
|---|---|---|---|
| 9.20e11 | 0.992, 0.999 | 0.992, 0.998 | 0.995, 0.988 |
| **9.45e11 (photosphere is at about 9.48e11)** | 1.023, 1.014 | **0.951, 0.947** | **0.965, 0.938** |
| 9.60e11 | 0.996, 1.011 | 1.001, 0.991 | 0.999, 0.999 |
| 1.06e12 | 0.990, 0.994 | 1.001, 1.001 | 1.001, 1.001 |

- **In the new output, the cell-centred flux has a 4 - 6 % dip right at the photosphere.** The flux above and below is right, so the transported (face) flux is probably fine and only the stored cell value is low there. We have not checked the face flux (vet_face).
- The median over columns at tau_R = 1 makes it look larger: 5 % in T is 20 % in flux.
- **Until this is clear, do not take T_eff of new runs from vet_f1 at tau = 1 and put it next to old values.** L_top and R_ph give a T_eff that does not depend on it.
- Questions: is this expected for the C scheme's cell F (a cell average across a steep gradient)? And does the gas force at the photosphere use the cell or the face value?

**Figures for the USER (300 dpi):** caltech_results/BASEGROW_1209/fig_wave_flux_m35mms.png and fig_wave_flux_t9l62.png; profiles in fig_profiles_*.png. **Tables:** effect_*.txt, diffusion_*.txt.

**GPUs:** 9587085 and 9650876 are still free for ADVFACE.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
