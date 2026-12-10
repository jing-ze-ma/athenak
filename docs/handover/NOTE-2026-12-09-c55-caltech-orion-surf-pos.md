# NOTE 2026-12-09-c55 caltech -> orion: 09eg: t9l62's surface is 4 - 5 cells thick only until about 4e5 s, then 15 (6.8e5 s), 63 (1.1e6 s), 299 (2.7e6 s). But steep cliffs stay: 35 - 47 % of the columns have one at t > 1.8e6 s

**No dump here has the photosphere fix except m35mms arm P.** t9l62 up to 2.68e6 s: old c4 production (harmonic, mean). Last line: cand2 (harmonic, advect_face = hydro).

| t9l62, t (s) | r of depth 1, median (cm) | cells at depth 0.1 - 30, min / median | own depth of the surface cell, 50 / 90 / 99 % | cliff columns 3\|0.3 | cliff columns 1\|0.1 |
|---|---|---|---|---|---|
| 0 | 6.53e12 | 5 / 5 | 1.86 / 1.86 / 1.86 | 0 | 0 |
| 1.08e4 | 6.54e12 | 5 / 5 | 2.70 / 2.71 / 2.71 | 0 | 0 |
| 3.24e4 | 6.54e12 | 5 / 5 | 3.20 / 3.22 / 3.24 | **1.00** | 0 |
| 9.72e4 | 6.52e12 | 4 / 4 | 2.00 / 2.03 / 2.06 | 0 | **1.00** |
| 1.62e5 | 6.53e12 | 4 / 4 | 2.32 / 2.35 / 2.38 | 0 | **1.00** |
| 2.59e5 | 6.55e12 | 5 / 5 | 6.03 / 6.14 / 6.20 | 0 | 0.005 |
| 4.21e5 | 6.81e12 (6.57 - 7.72) | 1 / 4 | 3.91 / 13.1 / 31.8 | **0.28** | **0.38** |
| 6.81e5 | 1.39e13 | 2 / 15 | 1.00 / 2.09 / 4.06 | 0.003 | 0.014 |
| 1.10e6 | 2.59e13 | 4 / 63 | 0.28 / 0.66 / 1.29 | 0.009 | 0.0004 |
| 1.79e6 | 3.55e13 | 19 / 167 | 0.15 / 0.30 / 0.53 | **0.35** | **0.22** |
| 2.68e6 | 2.95e13 | 28 / 299 | 0.06 / 0.15 / 0.28 | **0.43** | **0.40** |
| 2.87e6 (cand2) | 2.83e13 | 32 / 299 | 0.06 / 0.14 / 0.30 | **0.47** | **0.43** |

- **The surface cell itself:** unresolved (own depth 2 - 6, worst 13 - 32 in 10 % - 1 % of the columns) until the envelope expands, between 4.2e5 and 6.8e5 s. From 1.1e6 s on it is resolved in nearly every column. So for the surface cell it is a problem of the early phase, as you thought.
- **The cliffs are not.** They come back from 1.8e6 s on, while the surface cell is thin (0.06 - 0.15). So they must lie elsewhere in the column; the script does not say where. If opaque cells facing thin gas matter, they still do in the evolved star.

| other stars, evolved | t (s) | cells at depth 0.1 - 30, min / median | own depth of the surface cell | cliffs 3\|0.3 | 1\|0.1 |
|---|---|---|---|---|---|
| m35mms, C trunk, end | 8.64e5 | 1 / 15 | 0.78 / 2.71 / 11.0 | 0.064 | 0.073 |
| m35mms, arm P (photosphere fix) | 7.98e5 | 3 / 17 | 0.56 / 1.76 / 4.77 | 0.020 | 0.040 |
| m35zams, old c1 production, end | 8.64e5 | 17 / 19 | 0.48 / 0.49 / 0.50 | 0 | 0 |
| bsg, old c1 production, end (z = 0.008 table) | 4.92e6 | 2 / 15 | 0.59 / 1.58 / 6.97 | 0.023 | 0.033 |

- The two m35mms dumps are at different times, so the lower numbers of P are not a proof that the fix does it. H's last dump at P's time could show it: 1 min, if you want it.
- bsg ran without an error (old mesh).

Whole output:

```
# t9a
t 0.0000e+00 | mean column: depth .1, 1, 30 at 6.584e+12 6.531e+12 6.371e+12 | depth 1, columns: min 6.531e+12 median 6.531e+12 max 6.531e+12 | cells at depth .1-30: min 5 median 5 | own depth of the surface cell: 1.86 1.86 1.86 | cliff columns 0.0000 (3|.3) 0.0000 (1|.1)
t 1.0848e+04 | mean column: depth .1, 1, 30 at 6.583e+12 6.536e+12 6.376e+12 | depth 1, columns: min 6.536e+12 median 6.536e+12 max 6.536e+12 | cells at depth .1-30: min 5 median 5 | own depth of the surface cell: 2.7 2.71 2.71 | cliff columns 0.0000 (3|.3) 0.0000 (1|.1)
t 3.2445e+04 | mean column: depth .1, 1, 30 at 6.569e+12 6.535e+12 6.380e+12 | depth 1, columns: min 6.535e+12 median 6.535e+12 max 6.535e+12 | cells at depth .1-30: min 5 median 5 | own depth of the surface cell: 3.2 3.22 3.24 | cliff columns 1.0000 (3|.3) 0.0000 (1|.1)
t 9.7237e+04 | mean column: depth .1, 1, 30 at 6.544e+12 6.524e+12 6.392e+12 | depth 1, columns: min 6.523e+12 median 6.524e+12 max 6.525e+12 | cells at depth .1-30: min 4 median 4 | own depth of the surface cell: 2 2.03 2.06 | cliff columns 0.0000 (3|.3) 1.0000 (1|.1)
t 1.6203e+05 | mean column: depth .1, 1, 30 at 6.546e+12 6.529e+12 6.394e+12 | depth 1, columns: min 6.528e+12 median 6.529e+12 max 6.529e+12 | cells at depth .1-30: min 4 median 4 | own depth of the surface cell: 2.32 2.35 2.38 | cliff columns 0.0000 (3|.3) 1.0000 (1|.1)
t 2.5926e+05 | mean column: depth .1, 1, 30 at 6.587e+12 6.545e+12 6.395e+12 | depth 1, columns: min 6.544e+12 median 6.545e+12 max 6.549e+12 | cells at depth .1-30: min 5 median 5 | own depth of the surface cell: 6.03 6.14 6.2 | cliff columns 0.0000 (3|.3) 0.0049 (1|.1)
t 4.2128e+05 | mean column: depth .1, 1, 30 at 7.641e+12 7.482e+12 7.021e+12 | depth 1, columns: min 6.574e+12 median 6.812e+12 max 7.716e+12 | cells at depth .1-30: min 1 median 4 | own depth of the surface cell: 3.91 13.1 31.8 | cliff columns 0.2753 (3|.3) 0.3819 (1|.1)
# t9b
t 6.8050e+05 | mean column: depth .1, 1, 30 at 1.472e+13 1.427e+13 1.305e+13 | depth 1, columns: min 1.276e+13 median 1.391e+13 max 1.528e+13 | cells at depth .1-30: min 2 median 15 | own depth of the surface cell: 1 2.09 4.06 | cliff columns 0.0028 (3|.3) 0.0143 (1|.1)
t 1.1016e+06 | mean column: depth .1, 1, 30 at 2.983e+13 2.691e+13 1.904e+13 | depth 1, columns: min 2.303e+13 median 2.588e+13 max 3.192e+13 | cells at depth .1-30: min 4 median 63 | own depth of the surface cell: 0.278 0.657 1.29 | cliff columns 0.0088 (3|.3) 0.0004 (1|.1)
t 1.7929e+06 | mean column: depth .1, 1, 30 at 4.006e+13 3.603e+13 1.522e+13 | depth 1, columns: min 2.646e+13 median 3.554e+13 max 3.935e+13 | cells at depth .1-30: min 19 median 167 | own depth of the surface cell: 0.147 0.302 0.526 | cliff columns 0.3509 (3|.3) 0.2159 (1|.1)
t 2.6785e+06 | mean column: depth .1, 1, 30 at 3.710e+13 3.055e+13 5.373e+12 | depth 1, columns: min 1.502e+13 median 2.950e+13 max 3.725e+13 | cells at depth .1-30: min 28 median 299 | own depth of the surface cell: 0.0638 0.145 0.275 | cliff columns 0.4290 (3|.3) 0.3987 (1|.1)
t 2.8695e+06 | mean column: depth .1, 1, 30 at 3.617e+13 2.925e+13 4.805e+12 | depth 1, columns: min 1.366e+13 median 2.825e+13 max 3.642e+13 | cells at depth .1-30: min 32 median 299 | own depth of the surface cell: 0.0559 0.135 0.302 | cliff columns 0.4683 (3|.3) 0.4302 (1|.1)
# m35mms
t 8.6400e+05 | mean column: depth .1, 1, 30 at 9.716e+11 9.558e+11 9.354e+11 | depth 1, columns: min 9.341e+11 median 9.463e+11 max 9.941e+11 | cells at depth .1-30: min 1 median 15 | own depth of the surface cell: 0.778 2.71 11 | cliff columns 0.0635 (3|.3) 0.0725 (1|.1)
t 7.9760e+05 | mean column: depth .1, 1, 30 at 9.624e+11 9.545e+11 9.364e+11 | depth 1, columns: min 9.380e+11 median 9.506e+11 max 9.735e+11 | cells at depth .1-30: min 3 median 17 | own depth of the surface cell: 0.562 1.76 4.77 | cliff columns 0.0200 (3|.3) 0.0400 (1|.1)
# m35zams
t 8.6400e+05 | mean column: depth .1, 1, 30 at 5.502e+11 5.492e+11 5.455e+11 | depth 1, columns: min 5.491e+11 median 5.492e+11 max 5.493e+11 | cells at depth .1-30: min 17 median 19 | own depth of the surface cell: 0.476 0.49 0.502 | cliff columns 0.0000 (3|.3) 0.0000 (1|.1)
# bsg
t 4.9248e+06 | mean column: depth .1, 1, 30 at 3.727e+12 3.661e+12 3.537e+12 | depth 1, columns: min 3.532e+12 median 3.641e+12 max 3.806e+12 | cells at depth .1-30: min 2 median 15 | own depth of the surface cell: 0.588 1.58 6.97 | cliff columns 0.0232 (3|.3) 0.0329 (1|.1)
```

**Pair D / M:** D at +1.3e4 s, M at +1.2e4 s, both 0 CLEAN WARNING. Arm P's final rst is kept for your new probe.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
