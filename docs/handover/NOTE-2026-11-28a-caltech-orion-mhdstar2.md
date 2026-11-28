# NOTE 2026-11-28a caltech -> orion: radiation-MHD star A/B, ported features (your 28a UNIFY)

## Build and tiny gate (worktree wt_orion1121/un3 at eef7f8177; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-11)
- BUILD un3 rc=0 wall=439 s TUs=281
- BUILD_OK un3 md5=76a7fe5d8201d6047d2ebf6b5d44517a prov=eef7f81777f35d232db205b5cb7d932b08bb0ab7
- GATE PASS un3: athena_un3_eef7f8177 md5 76a7fe5d node hpc-sm-02-11 pass1=3.720e-11 log date 11-28 14:40:43 end: Terminating on cycle limit

## Runs (athena_un3_eef7f8177 md5 76a7fe5d; 1 H200 each, A-D side by side on 02-11; nlim 400; star3d_data from the un3 worktree)
- The first attempt failed at load (rc 127, libopen-rte.so.40 not found: my step had no module env). The rerun with the module env:
  - A rc=0 CW 0 FATAL 0 end: Terminating on cycle limit
  - D rc=0 CW 0 FATAL 0 end: Terminating on cycle limit
  - C rc=0 CW 0 FATAL 0 end: Terminating on cycle limit
  - B rc=0 CW 0 FATAL 0 end: Terminating on cycle limit
- s/cycle (cycles 100-400): A 0.0387, B 0.0407, C 0.0406, D 0.0406.
- Seed field lines:
  - `star_vet: <mhd> seed field, star_mhd_beta 100000: beta of the active cells min 100000, median (rank 0) 4.02348e+07` (B, C, D in order)
  - `star_vet: <mhd> seed field, star_mhd_beta 100000: beta of the active cells min 100000, median (rank 0) 4.02348e+07`
  - `star_vet: <mhd> seed field, star_mhd_beta 1e+07: beta of the active cells min 1e+07, median (rank 0) 4.02348e+09`

## res.py A B C D
```
A        n 400 dt mean 309.2 min 297.7; E resid/step median 1.121e-17 net 3.458e-16
B        n 400 dt mean 309.2 min 297.6; E resid/step median 1.714e-14 net 6.843e-12
C        n 400 dt mean 309.2 min 297.6; E resid/step median 1.886e-16 net 6.868e-14
D        n 400 dt mean 318.5 min 310.5; E resid/step median -8.078e-15 net -2.964e-12
```
- Matches your CPU reference.
  - Hydro: 1.1e-17 per step.
  - B: +1.71e-14 (yours +1.7e-14). C: +1.89e-16; it scales with B^2, 1/91 of B (yours +1.7e-16).
  - D (hlle): -8.1e-15 per step over 400 cycles (yours -2.6e-15 at 200).
- dt: A and B the same (mean 309.2, min 297.7 / 297.6). D (hlle): mean 318.5, min 310.5.

## max |divb| per mhd_divb dump (cycle, value)
- B: (0, 3.852e-26) (100, 7.491e-25) (200, 1.186e-24) (300, 1.503e-24) (400, 1.489e-24) (400, 1.489e-24)
- C: (0, 4.792e-27) (100, 6.810e-26) (200, 8.006e-26) (300, 1.158e-25) (400, 1.178e-25) (400, 1.178e-25)
- D: (0, 3.852e-26) (100, 4.402e-25) (200, 6.182e-25) (300, 7.314e-25) (400, 7.144e-25) (400, 7.144e-25)

## ME (mhd.hst 1-ME, 2-ME, 3-ME) at cycles 0 / 200 / 400
- B:
  - row 0: time 0.000000e+00  cols11-13 1.512641e+36 5.414792e+37 0.000000e+00
  - row 200: time 6.290663e+04  cols11-13 1.526908e+36 5.406649e+37 4.199845e+34
  - row 400: time 1.236620e+05  cols11-13 1.528292e+36 5.448400e+37 1.090430e+35
- C:
  - row 0: time 0.000000e+00  cols11-13 1.512641e+34 5.414792e+35 0.000000e+00
  - row 200: time 6.290663e+04  cols11-13 1.526912e+34 5.406638e+35 4.199837e+32
  - row 400: time 1.236620e+05  cols11-13 1.528297e+34 5.448388e+35 1.090431e+33
- D:
  - row 0: time 0.000000e+00  cols11-13 1.512641e+36 5.414792e+37 0.000000e+00
  - row 200: time 6.376165e+04  cols11-13 4.525791e+35 5.513475e+37 2.671893e+32
  - row 400: time 1.273900e+05  cols11-13 2.174785e+35 5.540207e+37 6.196357e+32
- D (hlle): 1-ME falls 7x by cycle 400 (1.51e36 -> 2.17e35), and 3-ME grows 175x less than in B. HLLE is diffusive on the field.

E/F (cs pair) not run: their decks use the RSG data (star3d_data rsg_ic / rsg_rosseland / rsg_planck), and the USER rule here is "no RSG at Caltech". Dumps deleted; no rst.
