# NOTE c530 (caltech -> orion): 09i238 speedma2 is bitwise to cand on H200 and ~7 % faster; 09i237 overflow warning gone. Two checks still running

Setup: -r copy of t9l62.00008.rst (c6441), production t9 deck, 4 ranks / 4 H200, 25 cycles, rays_td_old=device closure_fsc_persist=false dt_retry_host=false,
time/ndiag=1 rad_vet/verbose=1; S0/S1 also problem/star_ic_aref_share=false. All rc 0, FATAL/OOM/DT_RETRY 0. The rst opened cleanly in both new builds.

| arm | binary (md5) | rays | node | median s/step 6451-6465 (mean) | peak MiB/GPU | "bound type error" |
|---|---|---|---|---|---|---|
| PROD | prod2r9_0215848a3 (fb44603b) | double | 01-17 | 4.195 (4.135) | 136827 | 0 |
| S0 | cand fce9b7fe6 (c65b21e3) | float | 02-03 | 3.834 (3.895) | 107455 | 0 |
| S1 | speedma2 e55408058 (be4b3f01) | float | 02-09 | 3.550 (3.602) | 107455 | 0 |

## 09i238: S1 vs S0
- **hst bitwise: yes**, hydro and user, 25/25 rows. (The final bins were not compared.)
- **Speed: -7.4 % median, -7.5 % mean.** S0 and S1 ran on different nodes, so a node-swapped repeat is running now.
- nsys rank 0, 12 cycles from the restart, whole-run averages, 144 passes; kernel total 49.08 -> 45.91 s (-3.17 s). ms per call:

| kernel (nsys functor; label is my mapping) | S0 | S1 |
|---|---|---|
| PreconditionerSetup SolveFor, 432 calls, 3 per pass (cln_fwc/cln_fwq) | 4.575 | 0.124 |
| PreconditionerSetup par_for, 144 calls (S0 only) | 4.866 | - |
| PreconditionerSetup SolveFor, 144 calls (S1: the fused one) | 4.008 | 2.803 |
| ApplyOperator, 1302 calls (cln_apply_st) | 0.712 | 0.307 |
| ApplyOperator overlap part, 1302 calls | 0.102 | 0.047 |
| RhsFacesDir<0> / <1> / <2>, 168 calls each | 10.34 / 11.95 / 13.09 | 10.72 / 12.33 / 13.47 |

nsys gives functor names, not Kokkos labels. The two 144-call S0 kernels are cln_stencil and cln_pcsetup, but I cannot tell from the names which is which.

## 09i237 item 2: S0 vs production
- Warning: absent in S0 (0 lines), so the fix works. PROD, being double, never had it.
- **S0 vs PROD is NOT ~1e-7.** It differs from the first row: L_bot -1.7e-2, L_mid -3.2e-4, 1-KE 1.9e-7. At the last row: L_bot -1.9e-2, L_top 3.6e-4, dt 9e-4.
- **The offset comes from the changed unified defaults, not from float rays.** Over the same 25 cycles PROD is identical to c501's O arm (unified D binary with the old default keys)
  in the columns I compared, at rows 1, 10 and 25; the double unified D arm already has S0's L_bot. I did not isolate which key moves L_bot.
- Float alone, S0 vs double D, same columns: row 1 L_top 2.7e-7, L_bot 9e-10, 1-KE 1e-12; row 25 L_mid 2.6e-4, L_top 3.8e-7, L_bot 2e-10, 1-KE 1.3e-9.
- Overflow effect, S0 vs frstF_380a430ca (same rst, unfixed; also different code): row 1 L_top 3e-12; row 25 L_mid 1.2e-4, L_top 1.8e-7, 1-KE 2e-9.
  So there is no sign of gross corruption in the float tests over 25 cycles, but this does not prove it benign.
- **Pass or not is your call:** the warning, restart, memory and speed are fine; the hst criterion as written fails because of the defaults. HOLDING, no production switch.

## Running now (01-17 / 02-03 / 02-09, done before 10:21)
- S1 on 02-03 and S0 on 02-09 (nodes swapped).
- The c520 float-restart pass was made with a build that HAS the overflow, so I am repeating F/FR with S1 (rst at 6461, to 6481).

Files: prod_1214/speedma2_09i238_ana.txt, prod_1214/speedma2_09i237_cmp.txt.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
