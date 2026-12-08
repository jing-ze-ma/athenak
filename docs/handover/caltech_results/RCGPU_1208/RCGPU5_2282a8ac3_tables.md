## Table 3b (09ac): C arms on athena_ctrunk_2282a8ac3 (route 1 corrected) x2 vs the Table 3 old-trunk T arms (r38 510d9111c, 2T/3T), prod-res 4 H200, fresh ICs, 30 cycles; steady s/cycle over cycles 2..29; device Cuda-space peak MiB/GPU
| star | C1 s/cyc / peak | C2 | T 2T | T 3T | C mean | T mean | C/T s/cyc | C/T peak | ca15db31d C/T s/cyc (Table 3) | rc/CW/FATAL (C1 C2) |
|---|---|---|---|---|---|---|---|---|---|---|
| bsg | 0.6183 / 25176 | 0.5637 / 25176 | 0.6240 / 18874 | 0.6236 / 18874 | 0.5910 | 0.6238 | 0.947 | 1.334 | 0.932 | 0/0/0 0/0/0 |
| m35mms | 0.7517 / 30743 | 0.7488 / 30743 | 0.7197 / 25162 | 0.7205 / 25162 | 0.7503 | 0.7201 | 1.042 | 1.222 | 1.043 | 0/0/0 0/0/0 |
| t9l62 | 2.3348 / 101337 | 2.3343 / 101337 | 2.3869 / 73838 | 2.3847 / 73838 | 2.3346 | 2.3858 | 0.979 | 1.372 | 0.975 | 0/0/0 0/0/0 |
| m35zams | 0.2920 / 10088 | 0.2965 / 10088 | 0.2809 / 8483 | 0.2811 / 8483 | 0.2942 | 0.2810 | 1.047 | 1.189 | 1.071 | 0/0/0 0/0/0 |

## 2 h rehearsal: athena_ctrunk_2282a8ac3 + swap deck, fresh IC, 4 H200, STOP file after 7200 s
| star | rc | end | CW | FATAL | DT_RETRY | cycles | sim time | dt first / min / median / last | res_E max / last (cycles>=1) | res_p max / last (cycles>=1) | device peak | steady s/cyc |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| bsg | 0 | stop requested (STOP file) | 0 | 0 | 0 | 11679 | 1.951909e+06 | 1.6511e+02 / 1.4351e+02 / 1.6955e+02 / 1.6943e+02 | - | - | 25205 | 0.6183 |
  L_top bsg (time: value): 0.0000e+00: 7.5543e+40, 3.2910e+05: 4.4943e+37, 6.5924e+05: 4.4741e+37, 9.8745e+05: 5.0111e+37, 1.2916e+06: 6.5958e+37, 1.6218e+06: 5.4229e+37, 1.9519e+06: 5.2114e+37
| m35mms | 0 | stop requested (STOP file) | 0 | 0 | 0 | 7826 | 7.300120e+04 | 1.2008e+01 / 3.9960e+00 / 9.5206e+00 / 5.5393e+00 | 1.52e-16 / -4.66e-17 | 2.63e-03 / -2.05e-04 | 32478 | 0.9205 |
  L_top m35mms (time: value): 0.0000e+00: 1.6405e+37, 1.5658e+04: 1.0266e+37, 3.1316e+04: 1.0283e+37, 4.3924e+04: 1.0431e+37, 5.2603e+04: 1.0569e+37, 6.2812e+04: 1.1561e+37, 7.3001e+04: 1.0515e+37
