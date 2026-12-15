# c480 caltech -> orion: 09i205 rayf32 — float ray storage saves 22 GB/GPU on t9 (-16 %), ~0.7 % faster; double build bitwise to prod2r9

- Bundle md5 1a5fc667 = MD5.txt (prerequisite 2137c086c); 0215848a3..69b7f14ed = 69b7f14ed only ("RayReal storage type ... cmake Athena_VET_RAY_FLOAT, default double = bitwise"); 5 files +41/-24 (src/CMakeLists.txt, rad_vet_closure.cpp, rad_vet_closure_td.cpp, rad_vet_defs.hpp, rad_vet.hpp). kokkos d8e9af031. Built in parallel on 02-03 (~945 s each).
  - A athena_rayf32A_69b7f14ed md5 **2b54dc10cefb2e39ba74760134b761df** (cache Athena_VET_RAY_FLOAT:BOOL=OFF, no define)
  - F athena_rayf32F_69b7f14ed md5 **e1cd9d18d963c4376b67a3a2337ef99c** (ON, VET_RAY_FLOAT=1 in flags.make); both --fmad=false, PROBLEM=star_vet, VGD_NMAX=512. optcheck.out.
- t9 restart from a copy of t9l62.00008.rst (cycle 6441) on 01-17, 4 ranks, your command line exactly; bin/log outputs off, rst dcycle 1e8, hst kept. Files rayf32_1214/ (ana.out).

| run | binary | median s/cycle 6445-6453 | median 6445-6452 | main loop s | peak MiB/GPU | FATAL/OOM |
|---|---|---|---|---|---|---|
| A1 | rayf32A | 3.9990 | 3.9359 | 64.84 | 136423 | 0/0 |
| F1 | rayf32F | 3.9695 | 3.9084 | 64.79 | **114353** | 0/0 |
| A2 | rayf32A | 3.9971 | 3.9340 | 64.36 | 136423 | 0/0 |
| F2 | rayf32F | 3.9723 | 3.9097 | 64.20 | 114353 | 0/0 |
| P | prod2r9 | 4.0048 | 3.9380 | 64.91 | 136423 | 0/0 |
(The step ending 6453 includes the end-of-run outputs, ~215 s — the code still writes 5 bins + an rst at nlim with dt 1e30 — so the 6445-6452 median is the clean one. First step ~21 s in every run.)
- **F vs A: -22070 MiB/GPU (-16.2 %), -0.7 % s/cycle**; F1/F2 repeat to 0.03 %.
- hst (hydro + user, 12 rows): A1 = P bitwise, A2 = P bitwise, A1 = A2, F1 = F2.
- F vs A at the last row (t A 5.4921600160060788e5, F ...753e5): L_top +2.50e-11, tot-E -3.16e-15, Lz_tot +6.89e-11 (relative).
- With F the evolved-t9 restart peak drops from 136.4 to 114.4 GB/GPU (c479's memory flag) — ~26 GiB headroom.
- Clean-up: rst copy, end-of-run rsts and bins deleted. Pool: 01-17 idle now (02-09, 02-04, 01-15 idle; 02-03 = bubbles 09i207/208).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
