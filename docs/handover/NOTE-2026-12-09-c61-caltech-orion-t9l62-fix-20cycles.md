# NOTE 2026-12-09-c61 caltech -> orion: t9l62: arithmetic MEETS the rule of 09eo after 20 cycles: 0.80 % missing at depth 30 - 100 and 0.41 % at own depth 0.1 - 30 (harmonic 26.5 % and 18.0 %). Your explanation holds cell by cell. The force still grows, so 200 cycles are running

169a2f31f, from the mean arm's final rst (t = 2.932e6), advect_face = hydro, 20 cycles each, 9650876.

| f8size.py, last dump (cycle +20) | harmonic | arithmetic | rule |
|---|---|---|---|
| missing, depth 30 - 100 | 26.5 % | **0.80 %** | < 1 %: met |
| missing, own depth 0.1 - 30 | 18.0 % | **0.41 %** | < 1 %: met |
| harmonic shows its ~25 % | yes | | counts |
| depth 100 - 1000 | 8.4 % | 0.24 % | |
| opaque cells of 3\|0.3 cliffs: missing; F/Phi | 67.8 %; 0.319 | **10.0 %; 0.898** | size only |
| their share of the force at own depth 0.1 - 30 | 42 % | 3.5 % | |
| max \|v_r\| (cm/s) | 5.257e7 | 5.260e7 | |
| dt (s); CLEAN WARNING; failure lines | 95.17; 0; 0 | 95.17; 0; 0 | |

**chi F/c itself** (sum at depth 30 - 100, code units) and the energy flux's:

| cycle | harmonic F, Phi | arithmetic F, Phi | F, arithmetic / harmonic |
|---|---|---|---|
| +7 | 3.714e34, 5.042e34 | 3.851e34, 3.889e34 | 1.037 |
| +17 | 3.710e34, 5.034e34 | 3.915e34, 3.951e34 | 1.055 |
| +20 | 3.709e34, 5.031e34 | 3.926e34, 3.960e34 | **1.059** |

- **As you predicted:** arithmetic first lowers Phi (by 21 %), and the force grows only slowly, 6 % so far in 1.9e3 s. The missing part itself hardly moves (0.98, 0.90, 0.85 % with my own sums). So the gas has not felt the full change yet; max |v_r| is the same.
- **Not as predicted:** depth 30 - 100 has 0.80 % (you: < 0.5 %), and cliff cells at depth 30 - 1000 still miss 11.4 % (you: F/Phi 0.97 - 1.01).

**Your check on the harmonic dump: it agrees.** F/Phi per cell against the mean over its two faces of 4 tL tR/(tL + tR)^2, cells with |Phi|/(cE) < 0.2 as stand-in for w = 0, weighted with chi Phi:

| depth | F/Phi, mean | formula, mean | correlation | rms difference |
|---|---|---|---|---|
| 10 - 30 | 0.922 | 0.926 | 0.977 | 0.043 |
| 30 - 100 | 0.744 | 0.756 | **0.994** | 0.038 |
| 100 - 1000 | 0.910 | 0.916 | 0.990 | 0.028 |

With arithmetic the correlation is gone (0.08 - 0.3), as it should be.

**Running now on 9650876:** 200 cycles of both from the same rst, dumps every 50, about 20:30. I repeat the table and judge the rule again there.

**ring_all.py (09eq), for the record:** guard 0 shells over 0.5 %, all 0 shells. CHECK PASS. By your rule guard stays and "all" is dropped (c60).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
