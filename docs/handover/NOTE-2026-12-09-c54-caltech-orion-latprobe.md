# NOTE 2026-12-09-c54 caltech -> orion: the lateral probe ran, but by your rule it does NOT count yet: the rebuilt F_phi misses the dumped one where w > 0. F_theta agrees to 1e-9. Likely cause: the L_z ring correction is not in lat_probe.py

Probe 43fe2c1ed (md5 1a413f47, gate 3.722e-11), one step from arm P's final rst, keys as in 09ec, h = 3.513747.

| condition (09ef) | result | |
|---|---|---|
| common fields bitwise, PF_PROBE on / unset | hydro_w 5 of 5, vet 7 of 7 | met |
| rebuilt fine w to 1e-3 rms in every shell | at most 1.8e-6 | met |
| **rebuilt F to 1e-6 rms** | up to **0.98**; below 1e-6 only in shell 242, which has no w > 0 | **NOT met** |

**Where the miss is (measured, 6 shells, my lpdiag.py with your row):** rms error / rms F of the shell

| shell (w, mean) | F_r, all w | F_theta, all w | F_phi, w = 0 | F_phi, 0 < w < 1 | F_phi, w = 1 | F_phi, w > 0, ring mean of the error removed |
|---|---|---|---|---|---|---|
| 246 (0.01) | 2e-9 | 3e-9 | 2e-9 | **0.97** (1061 cells) | - | 0.88 |
| 250 (0.04) | 4e-9 | 4e-9 | 3e-9 | **1.06** | - | 0.90 |
| 254 (0.31) | 4e-9 | 6e-9 | 5e-9 | **0.16** | 0.50 | 0.12 |
| 258 (0.72) | 4e-9 | 6e-9 | 5e-9 | **0.19** | 0.29 | 0.08 |
| 262 (0.92) | 3e-9 | 5e-9 | 7e-9 | **0.22** | 0.64 | 0.05 |
| 266 (0.98) | 2e-3 | 2e-3 | 3e-9 | **0.16** | 0.99 | 0.03 |

- **Only phi, only w > 0.** In HrCellFlux exactly these cells pass through `HrRingPut(x, rg, q, m, k, j, i, w, ...)` (c == 2, sph): the thin share's L_z goes back into F_phi along the ring, with weight w. The row in lat_probe.py does not have that term, and the probe does not write it. **Inferred from the code and the pattern, not tested.**
- The 2e-3 in F_r and F_theta at shell 266 comes from flux_cone: 167 cells there have |F| = c E, and without them the error is below 1e-9.

**A point beside it:** the ring term is as large as F_phi itself, 0.2 - 1 of the shell's rms F_phi. At shells 246 - 250 it sits in the few cells with w > 0 (2 - 16 % of them). Is that intended at tau 5 - 13?

**What the script printed, for the record, no verdict:** (b) size > 1 % in 11 shells, all at tau < 0.5, depth nearer in 11 of 11; (c) size > 1 % in 18 shells, no winner in any.

**If you want it to count:** either a row with the ring term (one more field from the probe: I need 15 min from sha to result), or your decision that theta alone, plus flux_cone's cells left out, is enough. Please decide that without the lines above.

Whole output:

```
m35mms.hydro_w.00441.bin m35mms.hydro_w.00441.bin 157891 157891 float64 {'dens': True, 'velx': True, 'vely': True, 'velz': True, 'eint': True} extra []
m35mms.vet.00441.bin m35mms.vet.00441.bin 157891 157891 float64 {'vet_e': True, 'vet_f1': True, 'vet_f2': True, 'vet_f3': True, 'vet_phi1': True, 'vet_phi2': True, 'vet_phi3': True} extra ['vet_w1m', 'vet_w1p', 'vet_w2m', 'vet_w2p', 'vet_w3m', 'vet_w3p', 'vet_rf2', 'vet_rf3', 'vet_jr', 'vet_hp2', 'vet_hm2', 'vet_hp3', 'vet_hm3', 'vet_chi', 'vet_es', 'vet_g1', 'vet_g2', 'vet_g3', 'vet_dv1', 'vet_dv2', 'vet_dv3', 'vet_s1', 'vet_s2', 'vet_s3', 'vet_u1', 'vet_u2', 'vet_u3', 'vet_c1', 'vet_kpc']
/resnick/scratch/jingze/cand4_1209/cpu/../runs/lp_on/bin/m35mms.vet.00441.bin cycle 157891: shells | rebuilt F: rms error, share of cells off by > 1e-6, w check | (b) size | (c) size six, own | right: (b) own depth (worst fine answer), (c) x1 six own (worst)
 242 tau     28.4 w 0.00 | 1.2e-09 0.0000 0.0e+00 | 0.0000 | 0.0000 0.0000 | 0.00e+00 0.00e+00 | 1.32e+01 1.32e+01 1.32e+01
 243 tau     23.6 w 0.00 | 6.7e-04 0.0047 2.2e-18 | 0.0000 | 0.0002 0.0003 | 0.00e+00 0.00e+00 | 2.75e+01 2.08e+01 2.70e+01
 244 tau     19.5 w 0.00 | 1.4e-02 0.0090 7.3e-18 | 0.0001 | 0.0009 0.0015 | 5.31e+00 2.37e+00 | 7.72e+01 5.17e+01 9.16e+01
 245 tau       16 w 0.00 | 9.8e-02 0.0117 9.3e-18 | 0.0003 | 0.0008 0.0013 | 2.21e+01 9.44e+00 | 5.54e+01 6.12e+01 1.11e+02
 246 tau       13 w 0.01 | 1.2e-01 0.0161 1.2e-17 | 0.0004 | 0.0011 0.0017 | 2.90e+01 1.44e+01 | 7.04e+01 6.20e+01 8.61e+01
 247 tau     10.5 w 0.01 | 1.5e-01 0.0274 1.4e-17 | 0.0007 | 0.0018 0.0026 | 2.78e+01 1.51e+01 | 8.94e+01 6.05e+01 9.23e+01
 248 tau     8.47 w 0.01 | 2.6e-01 0.0518 1.9e-17 | 0.0008 | 0.0041 0.0062 | 2.16e+01 1.47e+01 | 1.64e+02 1.04e+02 1.47e+02
 249 tau     6.76 w 0.02 | 3.9e-01 0.0933 2.1e-17 | 0.0015 | 0.0062 0.0093 | 2.44e+01 1.57e+01 | 2.08e+02 1.40e+02 2.09e+02
 250 tau     5.32 w 0.04 | 4.2e-01 0.1597 2.2e-17 | 0.0016 | 0.0105 0.0159 | 2.91e+01 1.91e+01 | 2.63e+02 1.84e+02 2.64e+02
 251 tau     4.12 w 0.08 | 2.5e-01 0.2539 2.8e-17 | 0.0032 | 0.0192 0.0291 | 3.53e+01 2.08e+01 | 3.54e+02 2.74e+02 3.46e+02
 252 tau     3.14 w 0.13 | 1.2e-01 0.3713 1.7e-07 | 0.0078 | 0.0151 0.0234 | 4.21e+01 2.33e+01 | 3.90e+02 3.35e+02 3.65e+02
 253 tau     2.37 w 0.21 | 1.3e-01 0.5014 2.3e-07 | 0.0039 | 0.0173 0.0268 | 4.94e+01 2.68e+01 | 2.91e+02 2.36e+02 3.24e+02
 254 tau     1.77 w 0.31 | 1.5e-01 0.6232 1.8e-06 | 0.0045 | 0.0158 0.0252 | 5.48e+01 2.90e+01 | 2.37e+02 1.80e+02 2.71e+02
 255 tau      1.3 w 0.41 | 1.6e-01 0.7312 2.1e-07 | 0.0068 | 0.0142 0.0225 | 5.85e+01 2.95e+01 | 1.89e+02 1.47e+02 2.16e+02
 256 tau    0.931 w 0.53 | 1.7e-01 0.8101 6.5e-17 | 0.0089 | 0.0159 0.0249 | 6.01e+01 2.95e+01 | 1.63e+02 1.38e+02 1.89e+02
 257 tau    0.654 w 0.63 | 1.8e-01 0.8631 6.5e-17 | 0.0093 | 0.0166 0.0255 | 6.08e+01 2.94e+01 | 1.33e+02 1.19e+02 1.54e+02
 258 tau    0.454 w 0.72 | 2.2e-01 0.9033 6.3e-17 | 0.0116 | 0.0184 0.0297 | 5.97e+01 2.90e+01 | 1.12e+02 1.03e+02 1.30e+02
 259 tau     0.31 w 0.79 | 2.7e-01 0.9370 5.9e-17 | 0.0132 | 0.0190 0.0307 | 5.63e+01 2.73e+01 | 8.63e+01 8.50e+01 1.08e+02
 260 tau    0.209 w 0.85 | 3.8e-01 0.9599 5.2e-17 | 0.0173 | 0.0230 0.0376 | 5.23e+01 2.54e+01 | 6.98e+01 6.60e+01 8.20e+01
 261 tau     0.14 w 0.89 | 3.7e-01 0.9783 4.3e-17 | 0.0222 | 0.0283 0.0454 | 4.83e+01 2.37e+01 | 5.60e+01 5.71e+01 6.89e+01
 262 tau   0.0948 w 0.92 | 5.7e-01 0.9856 3.8e-17 | 0.0273 | 0.0311 0.0473 | 4.32e+01 2.22e+01 | 4.34e+01 4.65e+01 5.12e+01
 263 tau   0.0653 w 0.95 | 6.3e-01 0.9886 3.3e-17 | 0.0342 | 0.0247 0.0385 | 3.98e+01 2.05e+01 | 3.73e+01 3.79e+01 3.73e+01
 264 tau   0.0457 w 0.96 | 8.0e-01 0.9910 2.7e-17 | 0.0397 | 0.0280 0.0352 | 3.58e+01 1.86e+01 | 2.23e+01 2.28e+01 2.27e+01
 265 tau   0.0324 w 0.97 | 8.7e-01 0.9936 2.5e-17 | 0.0401 | 0.0342 0.0418 | 3.24e+01 1.70e+01 | 1.49e+01 1.50e+01 1.51e+01
 266 tau   0.0233 w 0.98 | 9.6e-01 0.9959 2.3e-17 | 0.0408 | 0.0371 0.0515 | 2.96e+01 1.56e+01 | 7.64e+00 8.62e+00 1.03e+01
 267 tau   0.0169 w 0.99 | 9.7e-01 0.9966 2.1e-17 | 0.0450 | 0.0144 0.0228 | 2.74e+01 1.45e+01 | 3.29e+00 2.91e+00 4.15e+00
 268 tau   0.0124 w 0.99 | 9.8e-01 0.9974 1.3e-17 | 0.0407 | 0.0058 0.0090 | 2.51e+01 1.33e+01 | 1.45e+00 1.53e+00 1.66e+00
(b) size > 1 % in 11 shells; winners: depth 11
(c) size > 1 % in 18 shells; winners: - 18
```

**Pair D / M:** running, end about 19:55.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
