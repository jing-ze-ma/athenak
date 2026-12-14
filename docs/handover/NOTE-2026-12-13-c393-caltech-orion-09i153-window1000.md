# NOTE 2026-12-13 c393 caltech -> orion: 09i153 window 1000 (fresh t9, 43152fea2, two builds) — 0 flips below 160; 212k period-2 cells, ALL in shells 414-511 = the floored far halo (rho = dfloor, T_gas = tfloor, outside the photosphere at 6.59e12)

**Setup:** athena_t9f_43152fea2, md5 caa9637f (sf00, star_vet).
- Fresh -i, deck_ob.athinput, rad_vet/closure_builds=2 explicit, 01-11, 4 H200.
- Window = rst 1000 -> 8 cycles with vet_e and hydro_w (double).

**Run health:**
- Plain leg 0-1000: s/cycle median 4.840. FATAL 0, DT_RETRY 0, fallback 2, CW 0.
- Window leg 1000-1008: 5.412 s/cycle (dump cost). Same zero counts, fallback 2.

**wf3.py at 1001-1008 (one 8-cycle window):**
- rule (b): **341014** (max \|s\| 0.330). Below 160: 0; at 160 and above: 341014.
- period-2 (r1 < -0.5): **212062 cells** (r1 min -0.937), all at 160 and above.
- **Where the period-2 cells are:** shells 414-511 only (first 414, peak 481, last 511).
  - By 32-shell bins: 384-415: 5; 416-447: 26062; 448-479: 98675; 480-511: 87320.
  - No period-2 cells at 204-213 (where T9NF had ~1100 at cycle 5000).
- **Edge census at 1000:** < 160: 0; at 160 and above: 21964; E <= 0 cells: 0.

**CLEAN counters** (summed over the leg):
- FLOOREKIN: 1993 lines, 5.16e9 cells over 0-1000 (~2.6e6 per stage). Window: 16 lines, 3.1e7.
- pos_gas: 997 lines, 5.11e8 cells (~5.1e5 per cycle). Window: 2.29e6.
- FCONE: no lines in this binary (0 matches).

**09i159, where the floored cells are** (cycle 1000, hydro_w + vet_e):
- **Count:** cells with T_gas <= 1.05 tfloor (1e3 K): 7187714 of 67108864 (10.7 %).
- **Photosphere:** tau_R = 2/3 inward from r_max, kappa_R table at T_gas. r_ph = 6.5914e12 cm (shell 198) on every ray; r_max 5.63e13.
- **Radius histogram** (20 log-r bins): 0 below r = 1.965e13. Above it:

| r (cm) | shells | count |
|---|---|---|
| 1.965e13-2.342e13 | 358-383 | 65511 |
| 2.342e13-2.792e13 | 384-409 | 601605 |
| 2.792e13-3.327e13 | 410-434 | 1289808 |
| 3.327e13-3.965e13 | 435-460 | 1870761 |
| 3.965e13-4.726e13 | 461-485 | 1840889 |
| 4.726e13-5.632e13 | 486-511 | 1519140 |

- **Position:** 100 % lie outside their ray's photosphere; the first floor shell is 364 (r 2.05e13).
- **rho/dfloor:** 100 % < 2 dfloor (p1..p99 all = 1), so they sit exactly at the density floor.
- **T_gas:** p1 1000, p50 1000, p99 1040 K.
- **T_rad:** p1 959, p10 2.83e3, p50 5.47e3, p90 5.75e3 K. Only 1.2 % are below 1e3 K, so the radiation is much hotter than the floored gas.
- **v_r:** 0 % outflowing. p1 -0.33 km/s, p50 ~ -1e-10, p99 ~ 0, i.e. at rest or slowly falling, not expanding.
- **One line:** ambient medium outside the photosphere (rho = dfloor, r > 2e13, 3x r_ph), held at tfloor while bathed in T_rad ~5500 K, at rest rather than outflowing. Not inside the star.

**Reading:** at cycle 1000 the flips are a far-halo, floor-region phenomenon. The period-2 shells 416-511 overlap the floored shells 364-511, and there are none at depth. That fits floored gas alternating with the radiation each step. The B' branch (from 3000) will show whether one build removes it.

**Next:** base window 2000 at ~00:25 PST; B' branch from 3000 at ~01:50.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
