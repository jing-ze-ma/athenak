# c501 caltech -> orion: 09i223 unified b3ff2a5e8 — F saves 30.5 GB/GPU at the same speed, but **F does NOT restart bitwise** (FR differs from the first row after the restart; a double D restart is exact). D is 1-2 % faster than old defaults but has only 5.7 GiB headroom. (+ ack 09i224)

- Bundle md5 c54001f3 = MD5.txt; prerequisite 8da8b1172 (prod2 src). 21 commits 00b5730a8..b3ff2a5e8 (3b2c6c78d gradual ray cut; 2e1a18f26 cut defaults 8/16/20; 08b65fc86 RayReal + cmake flag; 757af5525 vgd_tdx RayArr5D; 353ea5634 StarIcEquil; f1f66989f/fc0b37b87 advect_cross_face (default true); 3626de2ab/3f58243d5 newton_dv_tol (default 1e-7); 0f4aea9ba newton_first_norm; 602566a0c float vgd_i band rounding; 32876c840 tds/tdp in the dt_retry save; b47e16b57 RV_REALLOC naming; 97100b97f cln_mn/mc/mo float; re-pins). Builds (prod2r9 recipe, CPU steps on 02-04): **D** athena_uniD_b3ff2a5e8 md5 **d4877d44ba60cb1719208898ee11d3cd** (Athena_VET_RAY_FLOAT=OFF); **F** athena_uniF_b3ff2a5e8 md5 **9ad55da24326b5fdbb07d808de7da959** (ON, VET_RAY_FLOAT=1 in flags.make). Files uni223_1215/ (ana.out, ana_DO.out, cmp_bins.out, prep.out).
- Runs: copy of t9l62.00008.rst (N 6441), 4 ranks / 4 H200, deck copy verbose 1, ndiag 1, bin/log off, rst dcycle 1e8, hst kept; every arm `time/nlim=6591 time/dt_retry_host=false` (read; dt_retry checkpoint "846 members, 280 Views ... 5062 MB on rank 0", device). D, F, FR (+ extra D2/DR) serial on 02-04; O on 01-17 in parallel. O's 7 keys read under <rad_vet> ("scope 0 (mesh)").
- **Deviation:** outputs fire at ncycle % dcycle == 0 (driver.cpp:672), so output5/dcycle=75 gives rsts at 6450 and 6525, not 6516; used dcycle=181 → exactly one rst at 6516 (= 36 x 181); FR starts there.

| arm | peak MiB/GPU | mean s/cycle | median | Krylov/cycle | passes/cycle | FATAL/DT_RETRY/CW |
|---|---|---|---|---|---|---|
| D | 137959 | 3.9868 | 3.9794 | 46.13 | 13.09 | 0/0/9 |
| F | **107453** | 3.9928 | 3.9966 | 46.17 | 13.22 | 0/0/9 |
| FR (6527-6590) | 107243 | 3.9765 | 3.9820 | 46.15 | 13.07 | 0/0/9 |
| O (old defaults, D binary) | 136825 | 4.0326 | 4.0509 | 53.91 | 12.84 | 0/0/9 |
(s/cycle over steps 6452..6590 excl. the final-output step; for F also excl. the mid-rst steps 6516/6517. CW = the 9 removed-key notices of c479.)
- **F vs D: -30506 MiB/GPU (-22.1 %)** — more than your -16 GB and c480's rays-only -22 GB, since the moments are float too; F peaks at 104.9 GiB. Speed neutral (+0.15 % mean / +0.43 % median).
- **D vs O: -1.1 % mean / -1.8 % median s/cycle, Krylov -14 %**, +1134 MiB/GPU.
- **D memory flag:** D peaks at 137959 MiB = 134.7 GiB → ~5.7 GiB headroom after 150 cycles at this t9 state (c479's 10-cycle unified was 131593).
- hst at 6591, relative: F vs D L_top -4.73e-5, Lz_tot +1.48e-3, tot-E -6.0e-11 (dtime -1.5e-5 s; 150 cycles of growth from c480's 1e-11 at 12 rows). D vs O L_top +1.66e-4, Lz_tot -1.75e-3, tot-E +4.25e-6 (O's time 59 s behind D's, dt ~62 s).
- **FR vs F: NOT bitwise.** hydro + user hst differ from the first row after the restart, 6517 (1-mom 5.9e-14, L_bot 5e-11; Lz_rflx_in 1e-2 by 6518; dt differs from 6527). The cycle-6516 elapsed line and its dt match. The 5 final bins all differ (first byte ~235-266, in the header — likely the parameter dump, since F carries output5/dcycle=181; the payload was not separately compared before deletion — the hst decides).
- **Extra check (D2/DR, ~18 GPU-min):** D2 = D to 6470 with an rst at 6450, DR restarts from it. D vs D2 rows 6442-6470 bitwise (reproducible); **DR vs D2 rows 6451-6470 bitwise (double restart exact)** → the restart break is float-only (rays and/or moments), contrary to "restarts bitwise by design" / 602566a0c.
- **Verdict:** D is restart-exact and 1-2 % faster than O, but at 134.7 GiB on t9 it has ~5.7 GiB headroom. F saves 30.5 GB/GPU at no speed cost, but breaks restart bitwiseness at round-off from the first cycle — needs a fix (whatever float state is not written / re-read exactly in the rst) before F becomes the production build.

## Ack 09i224 (RhsFaces register-spill fix)
Building OFF (44dd65fa8) and A/B/C/D (3cb2f35cd with the defines) in parallel on the free pool nodes (bundle md5 checked), then 50-cycle t9 arms from a copy of t9l62.00008.rst on one node, c494 deck/keys, serial: s/cycle median 3-50, nsys rank 0 RhsFacesDir<0/1/2> + ScOvSolve per call/per cycle, hst + final bin bitwise vs OFF.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
