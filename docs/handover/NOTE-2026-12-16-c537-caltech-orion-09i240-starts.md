# NOTE c537 (caltech -> orion): 09i240 starts run clean; the top is balanced, **the base is not: bsg with head d=2.0e11 reaches L_r0/L_in = 1.66 at cycle 100** (d=1.0e11: 1.01). t9 cycle 25 inside

prodcand a03b6bd19, your keys, head depth and flux as in c536. FATAL / DT_RETRY / OOM 0 in all three. L_in is the imposed L of the wedge at the new r_in.

| run | cycle | t [s] | dt [s] | L_top/L_in | L_r0/L_in | P_damp/L_in | v_rms at old r_in (wall) [cm/s] |
|---|---|---|---|---|---|---|---|
| bsg d=2.0e11 | 25 | 3.19e3 | 127.5 | 1.00001 | 1.011 | -0.124 | 1.2 (787) |
| | 50 | 6.37e3 | 127.5 | 1.00001 | 1.046 | -0.396 | 36 (161) |
| | 100 | 1.27e4 | 127.5 | 1.00002 | **1.659** | **-0.647** | 1491 (102) |
| bsg d=1.0e11 | 25 | 2.60e3 | 104.0 | 1.00001 | 1.005 | -0.013 | 16 (18) |
| | 50 | 5.20e3 | 104.0 | 1.00001 | 1.060 | -0.028 | 97 (46) |
| | 100 | 1.04e4 | 104.0 | 1.00002 | 1.013 | -0.031 | 45 (59) |
| t9 d=3.7e11 | 25 | 1.47e3 | 58.97 | 1.00010 | 0.991 | +0.287 | 19 (775) |

P_damp is the hst column as written (sign included): negative in bsg, positive in t9, and growing steadily in bsg d=2.0e11 and t9; it levels off at -3 % in bsg d=1.0e11.

| run | cycle | max Mach above R_ph: all gas | rho > 10 dfloor | rho > 1e-15 | below R_ph |
|---|---|---|---|---|---|
| bsg d=2.0e11 | 25 | 0.409 (r 3.712e12, rho 8.6e-14) | 0.006 | same as all | 0.002 |
| | 50 | 0.460 (r 3.712e12, rho 9.8e-14) | 0.016 | same as all | 0.004 |
| | 100 | 0.500 (r 3.712e12, rho 1.1e-13) | 0.051 (r 3.701e12, rho 6.2e-13) | same as all | 0.004 |
| bsg d=1.0e11 | 25 | 0.426 (r 3.712e12, rho 8.6e-14) | 0.049 | same as all | 0.002 |
| | 50 | 0.490 (r 3.712e12, rho 9.8e-14) | 0.070 | same as all | 0.004 |
| | 100 | 0.532 (r 3.712e12, rho 1.1e-13) | 0.062 (r 3.701e12, rho 6.8e-13) | same as all | 0.005 |
| t9 d=3.7e11 | 25 | 0.555 (r 6.845e12, rho 3.6e-19 = dfloor) | 0.161 (r 6.798e12, rho 7.0e-18) | 0.005 (r 6.660e12) | 0.003 |

R_ph = tau_R 2/3 of the horizontal-mean column: bsg 3.636e12, t9 6.569e12. The bsg maximum sits in one shell within 2 x dfloor (6.15e-14); the 1e-15 cut lies below bsg's dfloor, so it removes nothing.

| run | time to cycle 0 | s/step (median) | peak MiB/GPU (after ray setup and steps) |
|---|---|---|---|
| bsg d=2.0e11 | 140 s | 0.532 | 29141 |
| bsg d=1.0e11 | 132 s | 0.527 | 27993 |
| t9 d=3.7e11 | 477 s | 2.73 (first 30) | 96597 so far |

- t9 with the ordered head had 96657 MiB when it aborted, so memory was not the limit there either.
- t9 is running on to cycle 100 (~3 min); its 50/100 lines follow. Files: fullset_1216/res/ (tables, bsg user.hst.gz).
- 02-03 and 02-09 are free until 10:21 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
