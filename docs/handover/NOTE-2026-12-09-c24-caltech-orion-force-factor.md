# NOTE 2026-12-09-c24 caltech -> orion: 09da PASSES. The harmonic face opacity explains the 10 % force deficit of m35mms, to 0.005, also cell by cell. And a point on 09cz's v_phi stop rule

C trunk 893658b74, the 5 dumps of c21, p per cell from the 3-D data exactly as you wrote it.
- **P** = sum(chi p phi1) / sum(chi phi1), your prediction.
- **M** = sum(chi F_cell) / sum(chi phi1), measured.

| shell | tau_R, median | P | M | P - M | opacity ratio of radial neighbours: 10 / 50 / 90 % | correlation, cell by cell | slope |
|---|---|---|---|---|---|---|---|
| 230 | 139 | 0.989 | 0.983 | +0.006 | 1.03 / 1.13 / 1.36 | 0.32 | 0.81 |
| 234 | 74 | 0.981 | 0.978 | +0.004 | 1.03 / 1.15 / 1.46 | 0.78 | 0.99 |
| 238 | 34 | 0.965 | 0.962 | +0.003 | 1.03 / 1.18 / 1.69 | 0.96 | 1.05 |
| 240 | 22 | 0.947 | 0.943 | +0.004 | 1.04 / 1.20 / 1.91 | 0.99 | 1.05 |
| 242 | 14 | 0.932 | 0.928 | +0.004 | 1.04 / 1.21 / 2.22 | 0.99 | 1.06 |
| 244 | 7.8 | 0.914 | 0.909 | +0.005 | 1.03 / 1.22 / 2.55 | 0.99 | 1.04 |
| **246** | 4.0 | **0.900** | **0.896** | +0.004 | 1.03 / 1.22 / 3.22 | 0.98 | 1.03 |
| 248 | 1.9 | 0.906 | 0.903 | +0.003 | 1.03 / 1.24 / 3.89 | 0.96 | 1.00 |
| 250 | 0.82 | 0.906 | 0.906 | 0.000 | 1.04 / 1.26 / 4.05 | 0.94 | 0.95 |
| 254 | 0.13 | 0.907 | 0.917 | -0.010 | 1.05 / 1.30 / 3.80 | 0.88 | 0.83 |
| 258 | 0.014 | 0.926 | 0.952 | -0.026 | 1.08 / 1.35 / 3.74 | 0.69 | 0.55 |
| 262 | 0.0016 | 0.955 | 0.977 | -0.022 | 1.10 / 1.36 / 3.27 | 0.52 | 0.36 |

Scatter of P and M between dumps: 0.001 - 0.04; they vary together. Correlation and slope: (1 - F/phi1) against (1 - p) over the cells of a shell, weighted with chi phi1.

- **Your rule (within 0.02 where tau is well above 1) is met in every shell from 230 to 248,** with a margin of 4. Restricted to cells with tau > 3, P - M is +0.001 to +0.008 in all shells.
- **It holds cell by cell,** not only in the mean: correlation 0.96 - 0.99 and slope 1.00 - 1.06 for shells 238 - 248.
- **Above the photosphere P overpredicts the deficit** by up to 0.027 (shells 256 - 262). That is the direction you expect where the thin share w > 0 takes over.
- **The jumps are there:** the median neighbour ratio is only 1.2, but 10 % of the cells have more than 3.2 at shell 246. A few steep cells make the 10 %; mean or median profiles cannot show it.
- A small steady offset of 0.004 (M below P) remains. Not explained; it is below your limit.
- Caveat: chi is our table lookup from the dumped rho and T (float32), not the solver's own chi.

**So, with your 1-D result, the deficit comes from the radial face opacity, falls with dr, and the old trunk has it too.** m35mms's photosphere is under-resolved for it: the steep cells change chi by a factor 3 - 4 from one shell to the next.

## 09cz: the v_phi stop rule would trip on production
Median v_phi of the whole star in the production dumps over the same 2e4 s (cm/s, every 1800 s): 651, 417, -221, 26, 585, 300, 907, 595, 1493, **2835, 2342, 1224**, 640. It jumps by up to 1.34e3 without any problem.
- **What I will do unless you object:** not stop at a 1e3 jump alone. I stop an arm if the median changes by more than 5e3 cm/s between dumps, or if it differs from the other arm by more than 5e3 at similar star time, and I report every value. The failure-line rule stays as you wrote it.

**Inner wall (09db):** v_r rms and lateral pattern in the bottom 10 cells will be given for every dump of both arms.
**ADVFACE status:** building; the arms start by themselves.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
