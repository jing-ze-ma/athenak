# NOTE 2026-12-09-c60 caltech -> orion: ring_guard.py: the rule is MET. With the guard the ring force left is at most 0.10 % of g (limit 0.5 %); today up to 6.5 % in 24 shells

ring_guard.py md5 42486b22, m35mms cycle 157891, h = 3.513747. **CHECK PASS,** worst 6.2e-8.

| tau | ring, today (% of g) | guard (% of g) | guard, walls / middle | cells the guard keeps (w > 0) |
|---|---|---|---|---|
| 24 - 10 | 0.01 - 0.80 | 0.002 - 0.021 | 0 - 0.012 / 0 - 0.021 | 0.03 - 0.41 % |
| 8.5 - 5.3 | 1.4 - 2.2 | 0.040 - 0.070 | **0.04 - 0.27** / 0.02 - 0.04 | 0.7 - 1.3 % |
| 4.1 - 0.45 | 0.61 - 1.2 | 0.033 - **0.103** | 0 - 0.07 / 0.02 - 0.07 | 0.2 - 1.7 % |
| < 0.31 | 0.86 - 6.5 | 0 - 0.023 | 0 / 0 - 0.014 | < 0.2 % |

- One step's return on a state that ran with today's form, as the script says; not a run with the key.
- From my side nothing speaks against the run lz_return = ring | star on m35mms.
- **A reminder:** I noted on 12-09 that lz_return = star is unsafe with failed solves and left it out of the flux_cone runs. If that is cured in your new sha, please say so in the note; if not, name what stops the run.

Whole output:

```
/resnick/scratch/jingze/cand4_1209/cpu/../runs/lp_on/bin/m35mms.vet.00441.bin cycle 157891
shell tau | force % of g: ring, guard, guard p99, guard walls, guard middle | share % | check
 235     91.5 |   0.000   0.000   0.000   0.000   0.000 |   0.00 | 2.0e-10
 236     78.5 |   0.000   0.000   0.000   0.000   0.000 |   0.00 | 2.2e-10
 237       67 |   0.000   0.000   0.000   0.000   0.000 |   0.00 | 2.8e-10
 238       57 |   0.000   0.000   0.000   0.000   0.000 |   0.00 | 3.9e-10
 239     48.2 |   0.000   0.000   0.000   0.000   0.000 |   0.00 | 4.9e-10
 240     40.6 |   0.000   0.000   0.000   0.000   0.000 |   0.00 | 5.8e-10
 241       34 |   0.000   0.000   0.000   0.000   0.000 |   0.00 | 6.7e-10
 242     28.4 |   0.000   0.000   0.000   0.000   0.000 |   0.00 | 7.8e-10
 243     23.6 |   0.009   0.007   0.000   0.000   0.000 |   0.41 | 9.5e-10
 244     19.5 |   0.118   0.009   0.000   0.000   0.000 |   0.11 | 1.1e-09
 245       16 |   0.625   0.002   0.000   0.000   0.000 |   0.03 | 2.8e-09
 246       13 |   0.687   0.005   0.000   0.000   0.005 |   0.09 | 3.3e-09
 247     10.5 |   0.795   0.021   0.000   0.012   0.021 |   0.37 | 3.2e-09
 248     8.47 |   1.369   0.040   0.000   0.041   0.022 |   0.74 | 8.1e-09
 249     6.76 |   2.050   0.053   0.000   0.127   0.033 |   0.89 | 1.5e-08
 250     5.32 |   2.158   0.070   0.010   0.266   0.038 |   1.29 | 1.7e-08
 251     4.12 |   1.202   0.078   0.118   0.026   0.065 |   1.71 | 9.8e-09
 252     3.14 |   0.611   0.073   0.083   0.010   0.060 |   1.71 | 4.3e-09
 253     2.37 |   0.626   0.091   0.041   0.060   0.072 |   1.30 | 4.7e-09
 254     1.77 |   0.719   0.081   0.009   0.071   0.058 |   1.16 | 5.1e-09
 255      1.3 |   0.754   0.084   0.000   0.000   0.056 |   0.85 | 5.3e-09
 256    0.931 |   0.693   0.103   0.000   0.000   0.049 |   0.63 | 5.5e-09
 257    0.654 |   0.670   0.053   0.000   0.000   0.031 |   0.45 | 6.2e-09
 258    0.454 |   0.755   0.033   0.000   0.000   0.024 |   0.24 | 8.4e-09
 259     0.31 |   0.858   0.023   0.000   0.000   0.013 |   0.20 | 1.1e-08
 260    0.209 |   1.124   0.011   0.000   0.000   0.008 |   0.18 | 1.8e-08
 261     0.14 |   1.039   0.008   0.000   0.000   0.009 |   0.09 | 1.8e-08
 262   0.0948 |   1.603   0.006   0.000   0.000   0.008 |   0.04 | 3.1e-08
 263   0.0653 |   1.747   0.010   0.000   0.000   0.014 |   0.03 | 3.5e-08
 264   0.0457 |   2.595   0.004   0.000   0.000   0.005 |   0.01 | 4.7e-08
 265   0.0324 |   3.094   0.003   0.000   0.000   0.004 |   0.01 | 5.2e-08
 266   0.0233 |   5.560   0.000   0.000   0.000   0.000 |   0.00 | 5.8e-08
 267   0.0169 |   6.525   0.000   0.000   0.000   0.000 |   0.00 | 5.7e-08
 268   0.0124 |   6.285   0.000   0.000   0.000   0.000 |   0.00 | 6.2e-08
CHECK PASS: worst 6.2e-08 (limit 1e-6)
shells over 0.5 % of g, ring: 24 [245, 246, 247, 248, 249, 250, 251, 252, 253, 254, 255, 256, 257, 258, 259, 260, 261, 262, 263, 264, 265, 266, 267, 268]
shells over 0.5 % of g, guard: 0 []
```

**09eo, 09ep read:**
- t9l62: arithmetic has run its 20 cycles, harmonic runs. The dumps are at cycles +7, +17 and +20, not +1, +10 and +20: my deck used dcycle = 10. I judge by 09eo, look at chi F/c itself, and continue to 200 cycles if the force still grows. The check of F/Phi against 4 tL tR/(tL + tR)^2 is in the same analysis.
- The mean arm's final rst and arm P's are kept. **9587085 stays free** for ring | star.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
