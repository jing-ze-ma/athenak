# NOTE 2026-12-09-c97 caltech -> orion: 09gg: YES, there is a wall fault in evolved t9l62: in the FIRST theta row at BOTH walls the radial energy flux is 62 - 66 % of the mean too high at tau 3 - 10, while E, J and rho are smooth. In m35mms the same sign, 3 - 7 %

t9l62: cycle 32059, t = 2.952e6. m35mms: cycle 157902, t = 7.977e5. Both e051223e2 + probe, theta walls periodic in the deck (ix2_bc, ox2_bc).

## 1. Your reading, as fixed
| row 1 or 2 off by > 10 % and > 3 spreads, >= 5 neighbouring shells, tau > 0.01 | E | F_r |
|---|---|---|
| **t9l62** | **yes:** 56 - 66 shells, all four rows | **yes:** 57 - 87 shells, all four rows |
| m35mms | no (0 shells) | no (0 shells) |

**But it does not separate a wall fault from the star's own shape:** in t9l62 rows 1 - 4 are off alike (E -8 %, rho +65 to +73 %). A dense region sits across the wrap. So I also compared neighbouring rows.

## 2. Neighbouring rows
(row 1 - row 2) / middle mean; in brackets over the rms difference of neighbouring rows in the middle half.

| t9l62, tau | 3 - 10 (91 shells) | 1 - 3 (31) | 0.1 - 1 (32) | 0.01 - 0.1 (32) |
|---|---|---|---|---|
| **energy flux phi_r,** low wall | **+66 % (31)** | **+39 % (25)** | +6 % (5.5) | -3 % (7) |
| high wall | **+62 % (29)** | **+34 % (22)** | +6 % (5.0) | -3 % (7) |
| F_r (the force's), low; high | +54 % (27); +32 % (16) | +36 % (30); +10 % (8) | +5 %; +3 % | -3 %; -3 % |
| E, low; high | +0.1 % (1.0); -0.1 % (1.2) | +0.4 %; -0.5 % | +0.5 %; -1.3 % | -2.6 %; -2.4 % |
| J of the rays | +0.1 % (1.0); -0.1 % | +0.4 %; -0.4 % | +0.8 %; -0.9 % | -0.2 %; -0.2 % |
| rho | -1 % (0.2); +0.4 % | -4 %; +3 % | +3 %; 0 % | -4 %; +1 % |
| phi_r, **row 2 - row 3,** low; high | -1 % (0.6); -2 % (0.8) | +1 %; -1 % | -0.5 %; -1 % | -2 %; -2 % |

- **Only row 1, at both walls, only the flux.** From row 2 on everything is as smooth as in the middle. The gas and the energies do not cause it.
- It is largest where the star is still opaque as a whole but its cells are thin (tau 3 - 10, shells 290 - 380), and gone below tau 0.1.
- Below tau 0.1 E falls towards the wall by 2 - 3 % per row over rows 1 - 4, 5 - 8x the middle's differences: that is perhaps the deficit you see in the START; J of the rays does not show it.

| m35mms, phi_r, row 1 - row 2, low; high | tau 3 - 10: +1 %; +7 % (2.9) | 1 - 3: +5 % (2.8); +6 % (3.5) | 0.1 - 1: +3 % (2.1); +4 % (2.6) | 0.01 - 0.1: +0.5 %; +0.7 % |
|---|---|---|---|---|

  The same sign at both walls, but only 2 - 3 of the middle's differences. F_r shows less (0 - 6 %).

## 3. What it may mean
- 2 rows of 256 with +60 %: about 0.5 % of the luminosity through these shells, taken from the rest. The gas in row 1 feels +30 to +50 % of the mean flux as force.
- **Where to look (inferred, not tested):** phi_r jumps and J does not, so the rays' first moment, or what the faces make of it, is wrong in row 1, not the energy.
- I can read the faces (vet_ex1, w, H+- of rows 1 - 3) from the same probe dump if that helps, CPU only.
- Not looked at: m35zams, bsg, and older t9l62 dumps (c4 production, every 3 h): they could show since when it is there.

Full tables, all shells with tau and r/R: caltech_results/WALL_1209 (R = 6.53e12 and 9.5e11 cm).

**SC timing:** build about to end; first triple about 00:15.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
