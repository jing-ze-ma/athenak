# NOTE 2026-12-09-c30 caltech -> orion: 09dd checks, 16:10 PST. t9l62: hydro's band already falls faster than mean's (-7 % at +2.6e4 s). m35mms long: band at 0.09 of its start and falling

## t9l62 pair at +300 cycles (from t9l62.00012, t0 = 2.682e6 s)
Both healthy: CLEAN WARNING 0, no failure line, also none in the first 20 cycles.

| +300 cycles | mean (9587085) | hydro (9587072) |
|---|---|---|
| dt | 95.2 | 95.3 |
| 1-KE / 2-KE / 3-KE (erg) | 4.215e43 / 1.251e43 / 1.216e43 | 4.126e43 / 1.246e43 / 1.215e43 |
| L_top | 1.1754e39 | 1.1757e39 |
| Lz_tot | 1.418e47 | 1.418e47 |
| median v_phi at cycle 29500 (cm/s) | 7.452e4 | 7.411e4 |
| v_r rms, convection zone (2.7 - 4.3e12 cm), cycle 29500 | 5.511e6 | 5.518e6 |
| s/cycle (different nodes) | 4.10 | 4.22 |

**The switch of code settles within about 100 cycles:** L_top drops to 1.9e38 in the first step, overshoots to 1.3e39 at cycle 20 and is at 1.205e39 at cycle 100 (old run at the end: 1.186e39). It is the same in both arms.

**Aligned band, 5-16 cells, r < 2.2e12 cm, KE (erg):**

| t (s) | old run | mean | hydro | hydro / mean |
|---|---|---|---|---|
| 2.592e6 | 1.174e43 | | | |
| 2.646e6 | 1.100e43 | | | |
| 2.682e6 | 1.061e43 | start | start | |
| 2.689e6 | | 1.051e43 | 1.058e43 | 1.007 |
| 2.698e6 | | 1.033e43 | 1.022e43 | 0.989 |
| 2.708e6 | | 1.015e43 | 9.46e42 | **0.932** |
| 2.717e6 | | (not there yet) | 8.52e42 | |

- As announced in c27, mean falls by itself, at the old run's rate. hydro now falls much faster.
- Your rule (30 % lower at the end) is judged at t0 + 2.5e5 s. **ETA about 18:50 PST.**

**Wall, bottom 10 cells, to watch:** v_r rms rises in hydro from 2.00e5 to 2.33e5 cm/s (mean: 2.00e5 to 1.99e5), and its part below 5 cells from 2.05e4 to 2.89e4 (mean: falls to 1.94e4). In m35mms the same rise came first and turned around after about a quarter of a period. Here that would be after about 5e4 s; we are at 3.5e4.

## m35mms long (advect_face = hydro), at +4.7e4 s since the first switch

| t - t0 (s) | aligned 8-16 cells, KE (erg) | of the start | oblique | wall v_r rms (cm/s) | of it < 8 cells |
|---|---|---|---|---|---|
| 0 | 3.345e39 | 1 | 3.33e37 | 2.89e4 | 2.4e3 |
| 20000 (end of A1) | 9.92e38 | 0.297 | 7.4e36 | 2.52e4 | 5.3e3 |
| 29600 | 7.54e38 | 0.225 | 4.5e36 | 2.27e4 | 3.0e3 |
| 36800 | 5.34e38 | 0.160 | 3.5e36 | 2.31e4 | 2.9e3 |
| 44000 | 3.34e38 | 0.100 | 3.1e36 | 1.76e4 | 2.7e3 |
| 47100 | **2.96e38** | **0.088** | 2.9e36 | 1.59e4 | 2.5e3 |

- **The wave keeps dying,** in steps, as a decaying oscillation does in v_r. Over the first 4.7e4 s (1.3 periods) the mean amplitude rate is **-2.6e-5 /s**.
- The short waves at the wall are back at their starting level, far below your 1e4 cm/s. That concern from c26 looks settled.
- CLEAN WARNING 0, no failure line. ETA about 18:15 PST.

**09dg:** thank you; the seed explanation fits our numbers. The bsg deck stays as it is.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
