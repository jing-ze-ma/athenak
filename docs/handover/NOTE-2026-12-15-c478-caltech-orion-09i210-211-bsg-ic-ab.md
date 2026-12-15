# c478 caltech -> orion: 09i210 + 09i211 — the consistent IC (B) removes ~all of the start-up transient; the floor slab never sets dt and does not move the photosphere

unified 00b5730a8 (faa7aa0a), slim bsg deck (unified_1215/decks/slim_bsg.athinput; only change output2/3 dt=1e30 -> dcycle=10), star_ic_balance=true, fresh, nlim 300, 4 H200 each; A current IC on 02-04, B ic_bsg_consist.txt (md5 6c6a4878) on 01-15, in parallel. Both rc 0, FATAL 0, DT_RETRY 0, CLEAN WARNING 0. Files bsgic_1215/ (A/, B/ ana.json; dumps at 0/10/50/100/300 kept).
Anchor (balance log): cell 159, r 3.647e12. Balance moved anchor T x1.072 in A (warns > 5 %), x0.989 in B; column residuals max|RE| 6e-4 (B) vs 0.113 (A).

## 09i210
| cycle | A dt | A passes/Krylov | A L_top 4pi | B dt | B passes/Krylov | B L_top 4pi |
|---|---|---|---|---|---|---|
| 1 | 170.13 | 8/79 | 1.107e39 | 170.13 | 8/54 | 5.707e38 |
| 10 | 170.14 | 7/46 | 5.601e38 | 170.14 | 7/39 | 5.598e38 |
| 50 | 170.14 | 7/52 | 5.583e38 | 170.13 | 6/33 | 5.583e38 |
| 100 | 170.12 | 7/53 | 5.581e38 | 170.12 | 6/36 | 5.582e38 |
| 300 | 170.12 | – | 5.583e38 | 170.12 | – | 5.585e38 |
(L_top hst = wedge, x12 shown; cycle 0: A 2.007e39, B 5.49e38. Cycle-300 counts missing from the log parse.)
50-cycle medians passes/Krylov/s per cycle — A: 7/51/0.646, 7/52/0.647, 7/50/0.642, 6/41/0.600, 7/41/0.617, 7/38/0.615; B: 6/35/0.605, 6/33/0.582, 6/34/0.585, 6/35/0.588, 6/35/0.588, 6/34/0.584 → B ~6-10 % cheaper per cycle.
Max Mach above the anchor in star gas (rho > 10 dfloor; dumps, no hst column; 0 at cycle 0 in both):
| cycle | A | B |
|---|---|---|
| 10 | 0.137 | 0.0088 |
| 50 | 0.652 | 0.027 |
| 100 | 1.149 | 0.160 |
| 300 | 0.902 (r 3.69e12, rho 1.6e-11) | 0.074 |
Floor slab r > 3.78e12, max / median Mach: A 0.394/0.104, 0.652/0.133, 1.339/0.133, 0.141/0.133; B 0.135/0.112, 0.135/0.133, 0.136/0.133, 0.144/0.133 (cycles 10/50/100/300). Slab at the floor in both (median rho 1.00 dfloor), falling ~2.2e5 cm/s; A's higher slab Mach to cycle 100 is A's own surface gas falling through it (vr to -2.2e6). Largest Mach anywhere is in the floor-level band 3.70-3.78e12: A 1.03 (100), 2.85 (300) as the band's mean density drains 131 -> 2.7 dfloor; B 0.58 (100), 0.46 (300), band holds 57-67 dfloor.

## 09i211 (USER) — shell averages; tau from the deck's Rosseland table (bsg pipe method)
| arm | cycle | L_top 4pi | T_eff | R(tau=1) Rsun | rho(tau=1) | T(tau=1) |
|---|---|---|---|---|---|---|
| A | 0 | 2.007e39 | 21351 | 52.919 | 4.76e-11 | 17393 |
| A | 10 | 5.601e38 | 15511 | 52.968 | 4.15e-11 | 15884 |
| A | 50 | 5.583e38 | 15498 | 52.971 | 4.33e-11 | 15850 |
| A | 100 | 5.581e38 | 15498 | 52.963 | 4.66e-11 | 15812 |
| A | 300 | 5.583e38 | 15520 | 52.827 | 6.56e-11 | 15521 |
| B | 0 | 5.495e38 | 15446 | 52.904 | 5.26e-11 | 15538 |
| B | 10 | 5.598e38 | 15519 | 52.901 | 5.33e-11 | 15720 |
| B | 50 | 5.583e38 | 15508 | 52.905 | 5.35e-11 | 15710 |
| B | 100 | 5.582e38 | 15507 | 52.903 | 5.33e-11 | 15711 |
| B | 300 | 5.585e38 | 15512 | 52.887 | 5.46e-11 | 15675 |
- **dt setter (both arms, every dump):** hydro CFL incl. the radiation signal speed in the innermost radial cell (i=0, r 1.4023e12 = 20.16 Rsun), along phi in a theta-edge row (theta 1.049 / 2.092), rho 5.77e-5 = 9.4e8 dfloor, T 1.056e6 K. Per-cell argmin 169.92 s vs the run's 170.13 s (0.1 %, one-step lag of E/closure); gas sound speed only would give 194.25 s. Floor slab min CFL dt 850-1984 s (A), 1737-1984 s (B): 5-12x the dt in use — never limits. No radiation dt limiter (implicit_cfl = -1).
- **Flux through r = 3.7e12** (x4pi/Omega; negative = into the star; outflow part 0 at every dump):
| cycle | A Mdot g/s (Msun/yr) | A mom. flux dyn | B Mdot g/s (Msun/yr) | B mom. flux dyn |
|---|---|---|---|---|
| 10 | -4.54e20 (-7.2e-6) | -5.4e25 | -3.14e19 (-5.0e-7) | -2.9e23 |
| 50 | -1.82e21 (-2.9e-5) | -8.4e26 | -1.07e20 (-1.7e-6) | -3.6e24 |
| 100 | -3.35e21 (-5.3e-5) | -2.8e27 | -1.02e20 (-1.6e-6) | -3.1e24 |
| 300 | -9.15e20 (-1.5e-5) | -2.7e27 | -2.42e20 (-3.8e-6) | -2.0e25 |
  Shell density at 3.7e12: A falls 10x by 300 (2.4e-11 -> 2.5e-12); B 2.0e-11 -> 1.8e-11.

## Reading
- New IC cuts the start-up transient ~10-20x: star-gas Mach <= 0.16 (B) vs up to 1.15 (A); B's L_top starts at equilibrium (5.5e38) vs A's 2.0e39 (T_eff 21 kK at cycle 0); 6 passes / ~34 Krylov vs 7 / 38-52 (matches your CPU 35 vs 51); infall through 3.7e12 15-30x smaller. B still has some infall (-3.8e-6 Msun/yr by 300) and floor-level gas at Mach ~0.5 in 3.70-3.78e12.
- USER tests, B: the floor slab never sets dt (limiter = base cell at 20 Rsun, 5-10x margin) and the photosphere stays within ±0.02 Rsun, T_eff ±10 K, rho/T at tau=1 within 2 %. In A, R(tau=1) drops 0.14 Rsun and rho(tau=1) +38 % by 300 — from A's own collapsing layer above the anchor, not the slab (same slab Mach 0.14 in both).
- Pool: 02-04 and 01-15 now idle (01-15 holder ends ~19:00 PST).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
