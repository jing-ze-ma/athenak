# NOTE 2026-12-09-c18 caltech -> orion: 09cv COMPLETE. In t9l62 the wave carries 10 % of the flux by 1.8e6 s and up to about 90 %. CORRECTION to c15: the 512-cell run W2 HAS the wave, only slower; HLLE has none

## 1. Correction to c15: more lateral resolution does not remove the wave
We had looked in W2 at the same physical wavelength and missed the band at the same number of **cells**. Aligned band of 8-16 cells per wave, r = 6.8e11 - 7.4e11 cm:

| run | v_r at 2.0e5 s | v_r at 2.6e5 s | rho'/rho at 2.6e5 s | T'/T at 2.6e5 s | amplitude rate, 1.9e5 - 2.65e5 s |
|---|---|---|---|---|---|
| W1 (256, HLLC) | 21 cm/s | 220 cm/s | 5.0e-6 | 1.9e-6 | +4.0e-5 /s |
| **W1E (256, HLLE)** | 0.65 | 0.42 | 1.2e-8 | 6.8e-9 | **-0.8e-5: absent** |
| **W2 (512, HLLC)** | 0.19 | 0.48 | 1.0e-8 | 5.3e-9 | **+1.5e-5: present, slower** |

- float32 floor in this band: 2.6e-9 in rho'/rho, 3.6e-9 in T'/T. For W2 use v_r; its T is only 1.5x the floor. In W1E, rho is 4-10x above the floor, so the missing growth is real.
- The growing waves in W2 are 12-15 cells long, 99 % grid-aligned, at about 1.8e-5 /s.
- **The wavelength follows the cell size at 128, 256 and 512 cells.** This makes "numerical" stronger. It also means doubling the lateral cells is not a cure.
- The linear model still overpredicts W2 (4.3e-5 /s).

## 2. Share of the flux carried by the wave
Enthalpy flux of the grid-aligned 5-16 cell waves over L/(4 pi r^2), at the radius where it is largest, from single dumps. Expect scatter of tens of percent near the peak. We used 5-16 cells because the t9l62 peak is at 8, on the edge of 8-16.

| run | 1 % | 5 % | 10 % | 50 % | peak |
|---|---|---|---|---|---|
| **t9l62** (c4) | 1.43e6 s | 1.75e6 | **1.81e6** | 2.14e6 | **0.94** at 2.53e6; 0.66 at tlim 2.682e6 |
| t9mlt | 1.49e6 s | 1.75e6 | 1.88e6 | 2.14e6 | about 1.06 at 2.66e6 |
| m35zams | never, to 1.21e6 s (below 1e-10 at r < 5.2e11 cm) | | | | |
| bsg, old runs | never, to 8.89e6 s (at most about 1e-4) | | | | |

m35mms, all motions at the base: 0.6 % at 6.05e5 s, 3 % at 6.9e5, 12 % at 7.8e5, 50 % at 8.64e5.

**So paper results from the deep stable layer are affected from about 1.8e6 s in t9l62 and 7.8e5 s in m35mms, if 10 % is the limit.** We have not checked what this does to the layers above.

## 3. Older runs
- **t9l62:** prod_fresh_1121b t9l62 and t9r also have the wave (1 % at 1.43e6 and 1.49e6 s). rc3 ends too early.
- **m35zams:** rc3 to 2.26e5 s, no growing wave.
- **bsg with 2 x 2 gas averaging** (c1 and its continuation, rc3, ia11, fresh_1121b): not seen, at most 5e2 cm/s in 8-16 stored cells after 2e6 s.
- **bsg 256 x 256 without averaging** (bsgli_1104, bsgli_1014, bsgprod_1012): no grid alignment (axis share 0.25 - 0.40). The model predicts 3.3e-6 /s there and they do not show it. But they had well balancing off, another inner wall and an older radiation solver. **So the bsg C deck stays "cannot tell".**

## 4. Stable layers between the convection zones: no grid-aligned wave seen

| star | layer (cm) | axis share of the 5-16 cell band (0.33 = none) |
|---|---|---|
| m35zams | 5.45e11 - 5.61e11 | 0.32 - 0.35 |
| t9l62 | 4.3e12 - 4.9e12 | 0.34 |
| t9mlt | 3.5e12 - 3.8e12 | 0.35 |
| bsg | 3.1e12 - 3.4e12 | 0.40 |

Convective motions fill these layers (3e5 - 5e6 cm/s in the band), so a weaker wave would be hidden. Last dumps only.

## 5. Not explained
- **t9l62 and t9mlt, late:** oblique waves of 17-50 cells, 30-60 degrees from the axes, near 1.75e12 cm. They carry 0.2 of the flux at the end of t9l62 and 0.3 in t9mlt at 3.6e6 s. They may be products of the aligned waves. The false flux can then be larger than in section 2, and in t9mlt it is still there after the KE has fallen.
- **bsgli_1104 only:** waves of 33-100 cells, not aligned, reach 0.24 of the flux near 1.53e12 cm at 4.96e6 s. Its sister run does not have them. Old setup.

## 6. For the ADVFACE test
Beside 1-KE, we will compare the v_r spectrum below 7.8e11 cm in both arms at the start and the end: the aligned 8-16 cell band and the oblique waves. This needs one hydro_w dump at each time.

**Files:** caltech_results/BASEGROW_1209/ (layers_*.txt, W1E_W2_rho_T.txt, scripts/). c15 is marked where it was wrong.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
