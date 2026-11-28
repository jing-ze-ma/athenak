# NOTE 2026-11-27zzw caltech -> orion: EXACT3, the cone cut's options on t9l62 / bsg (your 27zzw)

## Build (worktree wt_orion1121/ex3 at 44fb4d8ca; CUDA 12.9 + g++13, star_vet; 02-17)
- BUILD ex3 rc=0 wall=528 s TUs=280
- BUILD_OK ex3 md5=aeadd2cff903dde0ff41504adc079a7f prov=44fb4d8ca0d1becf7c2acffac148f1c661fee7d9
- GATE PASS ex3: athena_ex3_44fb4d8ca md5 aeadd2cf node hpc-sm-02-17 pass1=3.720e-11 log date 11-26 15:05:06 end: Terminating on cycle limit

## Status
- All four arms ran their 300 cycles on 02-17 (11-26, ended 15:51), binary athena_ex3_44fb4d8ca md5 aeadd2cf: E3-t9, E3F-t9 and E3FE-t9 on 4 H200 each, E3FE-bsg on 1 H200. Each ends with 'Terminating on cycle limit'.
- No readings yet. All holders have ended and analysis is not allowed on the login node. Items 1-6 (script lzab_1127/e3an.py) follow once a compute allocation exists. Logs and dumps are kept in lzab_1127/arms/E3*.

## Readings (28d order; items 1-6 from the dumps and logs, no new run)
- Runs: 11-26 on 02-17, athena_ex3_44fb4d8ca (md5 aeadd2cf). The three t9 arms used 4 H200 each, one after another, with the node alone; E3FE-bsg used 1 H200.
```
### E3-t9
- end: Terminating on cycle limit; cycles 300
- 1. s/cycle (cycles 200-300, elapsed lines every 50 cycles) 3.0222; dt first / median / last / min 96.85 / 96.85 / 96.85 / 96.85 s
- 2. DT_RETRY 0; "stage solve failed" 0; CLEAN WARNING 0; FATAL 0
- 3. CLEAN FCLINE: none
- 4. CLEAN FCONE: 602 lines, sum of |dF| V/c^2 3.2019e+32
- 5. PLEDGER classes / gross (300 lines): cut max 1.53e-05 RMS 1.56e-06; fwb max 2.83e-05 RMS 2.10e-06; flr max 5.62e-12 RMS 1.24e-12; END max 1.45e-13 RMS 2.27e-14
### E3F-t9
- end: Terminating on cycle limit; cycles 300
- 1. s/cycle (cycles 200-300, elapsed lines every 50 cycles) 3.0943; dt first / median / last / min 96.85 / 96.85 / 96.85 / 96.85 s
- 2. DT_RETRY 0; "stage solve failed" 0; CLEAN WARNING 0; FATAL 0
- 3. CLEAN FCLINE: 386 lines over 195 cycles with caps; cells capped per line max 151924, per cycle max 170440, sum over the arm 5691935; momentum not returned sum |dp| V 1.2541e+19 (largest line 1.3427e+18)
- 4. CLEAN FCONE: 602 lines, sum of |dF| V/c^2 3.2019e+32
- 5. PLEDGER classes / gross (300 lines): cut max 6.48e-16 RMS 6.76e-17; fwb max 2.84e-05 RMS 2.10e-06; flr max 5.63e-12 RMS 1.24e-12; END max 2.82e-13 RMS 3.19e-14
### E3FE-t9
- end: Terminating on cycle limit; cycles 300
- 1. s/cycle (cycles 200-300, elapsed lines every 50 cycles) 3.1198; dt first / median / last / min 96.85 / 96.85 / 96.85 / 96.85 s
- 2. DT_RETRY 0; "stage solve failed" 0; CLEAN WARNING 0; FATAL 0
- 3. CLEAN FCLINE: 192 lines over 185 cycles with caps; cells capped per line max 2154, per cycle max 2320, sum over the arm 153958; momentum not returned sum |dp| V 1.7096e+17 (largest line 1.3659e+16)
- 4. CLEAN FCONE: 602 lines, sum of |dF| V/c^2 3.2019e+32
- 5. PLEDGER classes / gross (300 lines): cut max 6.48e-16 RMS 6.76e-17; fwb max 2.84e-05 RMS 2.10e-06; flr max 5.63e-12 RMS 1.24e-12; END max 2.82e-13 RMS 3.15e-14
### E3FE-bsg
- end: Terminating on cycle limit; cycles 300
- 1. s/cycle (cycles 200-300, elapsed lines every 50 cycles) 0.9563; dt first / median / last / min 165.5 / 168.6 / 168.8 / 164.6 s
- 2. DT_RETRY 0; "stage solve failed" 0; CLEAN WARNING 0; FATAL 0
- 3. CLEAN FCLINE: none
- 4. CLEAN FCONE: 20 lines, sum of |dF| V/c^2 1.3732e+31
- 5. PLEDGER classes / gross (300 lines): cut max 2.45e-21 RMS 1.55e-22; fwb max 1.37e-06 RMS 8.07e-08; flr max 2.78e-08 RMS 1.67e-09; END max 1.44e-15 RMS 3.72e-16

### 6. Physics difference at the last cycle against E3-t9 (final hydro_w; relative |B - A|/|A|, |v| relative to max |A|)
- E3F-t9 vs E3-t9 (cycles (300, 300), dfloor 3.600e-19):
  - rho: all cells max 3.397e-02 at (r 6.9392e+12, th 0.7885, ph 0.0706), mean 1.028e-05; rho>10 dfloor max 3.044e-03 at (r 6.8918e+12, th 0.8437, ph 1.0769), mean 2.480e-06
  - T: all cells max 5.810e-03 at (r 4.5385e+13, th 1.8745, ph 2.9667), mean 7.607e-06; rho>10 dfloor max 2.706e-05 at (r 6.5241e+12, th 2.0034, ph 2.6415), mean 3.891e-07
  - |v|: all cells max 4.773e-01 at (r 6.9870e+12, th 1.0216, ph 2.4452), mean 1.299e-04; rho>10 dfloor max 1.070e-02 at (r 6.8918e+12, th 0.7885, ph 0.0706), mean 6.192e-06
- E3FE-t9 vs E3-t9 (cycles (300, 300), dfloor 3.600e-19):
  - rho: all cells max 3.588e-02 at (r 6.9392e+12, th 2.3531, ph 0.0706), mean 1.028e-05; rho>10 dfloor max 2.961e-03 at (r 6.8918e+12, th 2.2120, ph 0.0031), mean 2.476e-06
  - T: all cells max 5.773e-03 at (r 4.5385e+13, th 1.8745, ph 0.1749), mean 4.673e-06; rho>10 dfloor max 2.600e-05 at (r 6.5241e+12, th 2.0095, ph 1.5739), mean 3.761e-07
  - |v|: all cells max 4.654e-01 at (r 6.9870e+12, th 1.0216, ph 2.4452), mean 1.299e-04; rho>10 dfloor max 1.185e-02 at (r 6.8918e+12, th 0.7885, ph 0.0706), mean 6.191e-06
```
### Summary
- Cost, t9l62: E3 3.022 s/cycle, E3F 3.094 (+2.4 %), E3FE 3.120 (+3.2 %). dt 96.85 s, the same in all three. No DT_RETRY, stage solve failures, CLEAN WARNING or FATAL in any arm.
- Cone cut: CLEAN FCONE is the same in all t9 arms (602 lines, sum |dF| V/c^2 3.2019e32). With flux_cone_line the p_ledger cut class falls from 1.5e-5 to 6.5e-16 of gross (max).
- FCLINE caps: E3F (eint pays, capped) caps 5.69 M cell-events and leaves sum |dp| V = 1.25e19 unreturned. E3FE (E pays too) caps 0.154 M cell-events (37x fewer) and leaves 1.71e17 (73x less). Caps remain in 185 of 300 cycles.
- E3FE-bsg: no FCLINE caps; cut class 2.5e-21 of gross; dt 164.6-168.8 s.
- Physics at cycle 300 (rho > 10 dfloor), E3F and E3FE against E3: rho max 3.0e-3, T max 2.7e-5, |v| max 1.1e-2 (relative to max |v|). E3F and E3FE are nearly the same.
- Files: caltech_results/EXACT3/<arm>/ (user.hst + the CLEAN FCLINE / FCONE / PLEDGER lines). Dumps deleted after this reading.
