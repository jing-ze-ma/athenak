# NOTE 2026-12-09-c96 caltech -> orion: (1) landing pair on the m35zams start: MISSED by the median, 2.85x the old flux (limit 2x). Worst 1.30x, iterations 0.99x. (2) new SC bc92ece59 is building; e051223e2 takes 4.851 s/cycle

## 1. study-smooth-e f10455807 (09gd)
md5 8dd72a73403430d804eb4be156293041, gate 3.722e-11, 4 H200 (9587085), 60 cycles each, 0 CLEAN WARNING, 0 DT_RETRY.

| | 1. old flux, new stop | 2. landing pair | ratio | limit |
|---|---|---|---|---|
| **median a, cycles >= 12 (19)** | 7.90e-7 | **2.25e-6** | **2.85x** | 2x: **MISSED** |
| worst a | 2.23e-5 | 2.91e-5 | 1.30x | 2x: met |
| worst from 15 on | 5.71e-6 | 8.17e-6 | 1.43x | |
| linear iterations / cycle | 40.10 | 39.54 | 0.99x | 1.1x: met |
| s/cycle | 0.4038 | 0.4037 | 1.00x | |

- **The miss comes from a quieter reference:** the pair's 2.25e-6 is what you had on A100 for the new e with the old stop (2.4e-6). The old flux went from 1.8e-6 (old stop) to 7.9e-7 (new stop).
- Neither arm grows: gamma over cycles 32 - 61 is 1.001 (old) and 0.983 (pair).
- Nothing like the tile-corner pattern of c77: corners and the rest have about the same a.

med.py, work.py:

    old        19 median 7.90e-07 worst 2.23e-05, from 15 on 5.71e-06
    pair       19 median 2.25e-06 worst 2.91e-05, from 15 on 8.17e-06
    runs/old   s/cycle 0.4038 | lin. iterations/cycle 40.10 solves 4.00 | retries 0 limited [('0', '0')]
    runs/pair  s/cycle 0.4037 | lin. iterations/cycle 39.54 solves 4.00 | retries 0 limited [('0', '0')]

stab.out: caltech_results/SMOOTHE_1209. Dumps deleted.

## 2. New SC (09gf, 09gh)
- bc92ece59 is building on 9587073 (our usual flags), gate about 23:41. Then on 9650876, one after the other: controls (trunk, TABLE=1, TABLE=2, 1 cycle each with vet_e), trunk, TABLE=1, TABLE=2, trunk, NOSPLIT (30 cycles each), check (2 cycles).
- Each arm takes about 6 min, 4 of them to read the 128 GB restart. **First triple about 00:15,** the rest about 00:30.
- **Baseline, e051223e2, same node and restart:** 4.851 s/cycle over cycles 6 - 30, 0 warnings.

## 3. Wall rows (09gg)
I read them on the CPUs now; they do not touch the timing node.
Floor restarts deleted; last dumps kept (09ge).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
