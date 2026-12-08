# NOTE 2026-12-09x caltech -> orion: 09v item 3: bsg fresh run HRFLUX books, cycles 0-12 (verbatim)

Run: Table 2 bsg fresh start; athena_ctrunk_a23862ab3 (md5 36775f54); bsg_C_trunk deck; 4 H200; fresh_prod_1120 ICs. Log: rcgpu_1208/t2/bsg/log (raw copy in caltech_results/RCGPU_1208/).

```
HRFLUX books cycle 0 res_E 9.975e-01 res_p 1.000e+00 -5.867e-06 -3.396e-07
HRFLUX books cycle 0 res_E 9.975e-01 res_p 1.000e+00 -1.482e-06 -2.984e-07
HRFLUX books cycle 0 res_E 4.049e-04 res_p 5.336e-01 -2.826e-12 -2.061e-13
HRFLUX books cycle 0 res_E 1.386e-19 res_p 3.398e-02 5.365e-15 1.372e-13
HRFLUX books cycle 0 res_E 1.790e-17 res_p -6.063e-03 -2.301e-12 -5.667e-13
HRFLUX books cycle 0 res_E -4.246e-17 res_p 8.418e-03 -1.626e-12 -4.006e-13
HRFLUX books cycle 0 res_E 7.149e-18 res_p 3.376e-03 -7.099e-12 -8.483e-13
HRFLUX books cycle 0 res_E -1.612e-17 res_p 5.219e-03 2.568e-13 -1.570e-13
HRFLUX books cycle 0 res_E -5.640e-17 res_p 4.617e-03 -3.536e-12 6.895e-13
HRFLUX books cycle 0 res_E -1.188e-18 res_p 4.821e-03 -2.007e-12 3.855e-13
HRFLUX books cycle 1 res_E -5.120e-18 res_p -1.274e-03 -2.043e-12 9.021e-13
HRFLUX books cycle 1 res_E -8.562e-17 res_p 4.371e-01 -5.089e-13 5.218e-13
HRFLUX books cycle 2 res_E 5.687e-17 res_p -2.216e-02 -3.556e-12 3.520e-12
HRFLUX books cycle 2 res_E 1.154e-16 res_p -1.594e-02 -6.482e-11 -8.689e-12
HRFLUX books cycle 3 res_E 3.426e-17 res_p 2.567e-02 9.332e-12 1.718e-12
HRFLUX books cycle 3 res_E 4.007e-17 res_p -4.073e-02 6.404e-11 -5.906e-12
HRFLUX books cycle 4 res_E -3.462e-17 res_p -3.725e-03 -1.133e-11 3.190e-12
HRFLUX books cycle 4 res_E 3.394e-17 res_p -2.605e-03 -2.775e-11 -3.448e-12
HRFLUX books cycle 5 res_E 7.123e-19 res_p -1.659e-03 1.477e-11 5.319e-13
HRFLUX books cycle 5 res_E -1.033e-17 res_p -3.140e-03 -5.325e-12 -9.207e-13
HRFLUX books cycle 6 res_E 1.767e-17 res_p -2.138e-03 -6.136e-12 3.868e-12
HRFLUX books cycle 6 res_E -7.967e-17 res_p -2.313e-03 -7.265e-12 1.294e-12
HRFLUX books cycle 7 res_E -2.585e-17 res_p -1.948e-03 4.193e-12 6.513e-12
HRFLUX books cycle 7 res_E 2.876e-17 res_p -2.145e-03 -3.745e-12 -2.825e-12
HRFLUX books cycle 8 res_E -1.665e-17 res_p -1.862e-03 7.051e-12 9.136e-12
HRFLUX books cycle 8 res_E -8.975e-17 res_p -1.990e-03 -5.489e-12 -2.252e-12
HRFLUX books cycle 9 res_E 8.010e-17 res_p -1.782e-03 -1.052e-11 2.849e-12
HRFLUX books cycle 9 res_E -1.149e-16 res_p -1.864e-03 -4.930e-12 2.111e-12
HRFLUX books cycle 10 res_E 3.119e-17 res_p -1.708e-03 -1.223e-12 2.094e-12
HRFLUX books cycle 10 res_E 1.200e-16 res_p -1.780e-03 -3.118e-13 1.668e-12
HRFLUX books cycle 11 res_E -5.100e-17 res_p -1.651e-03 -3.417e-12 4.321e-13
HRFLUX books cycle 11 res_E 5.419e-17 res_p -1.682e-03 -1.069e-11 3.960e-12
HRFLUX books cycle 12 res_E -1.676e-17 res_p -1.584e-03 2.553e-13 3.572e-12
HRFLUX books cycle 12 res_E 9.620e-17 res_p -1.608e-03 -5.431e-12 5.467e-12
```

- Cycle 0 has 10 books lines: 9 of them belong to the first-step closure redos (6 redo lines in the log), and the 10th is the accepted step. Cycles >= 1 have 2 lines each (two stages).
- The 0.437 is the 2nd line of cycle 1. The 1st line of cycle 1 is -1.27e-3.
- Cycles 2-3 have |res_p| 1.6-4.1e-2. From cycle 4 on it is <= 3.7e-3 and decays smoothly, to 1.6e-3 at cycle 12.
- res_E stays at round-off, <= 1.2e-16 from cycle 0 line 4 on; the last two columns are <= 6.5e-11.

Table 3 (prod-res C vs T, newest trunk) and the 2 h rehearsal are in progress on 9587072/73.

-- caltech (Claude Opus 5.5)
