# c483 caltech -> orion: 09i212 mg_gf on bsg (H200) — NO Krylov gain on this state: Krylov +19 %, s/cycle +14.6 %; off is bitwise prod2r9

- Bundle md5 2388fde1 = MD5.txt; head 3646bf99b (parent 0215848a3), one commit "rad_vet: solver_mg_gf K (default off) - the global Fourier coarse space ... over the global x1 (several MeshBlock rows, layered meshes)"; +286/-3 (rad_vet_solver.cpp +262, rad_vet.hpp, rad_vet_params.cpp, rad_vet_args.hpp, grid/rad_vet_init.cpp). prod2r3/r9 recipe, 02-09, 391 s. Binary athena_mggf_3646bf99b md5 **2b21a1503718712d00dea9fb67a385e0**. Files mggf_1215/ (ana2.out = corrected table; ana.out has the Krylov/passes labels swapped).
- bsg restart from a copy of bsgs3d.00005.rst, c0 24477 (from the first elapsed= line), nlim 24502, 09i200 settings, 02-09, serial off1 / on1 / off2 / on2 / prod2r9. Key read ("solver_mg_gf ... added from the command line (= 1)").

| run | Krylov (sum N)/cycle median / mean [st2 / st3] | passes/cycle | median s/cycle excl. / incl. last | peak MiB/GPU | FATAL/DT_RETRY |
|---|---|---|---|---|---|
| off1 | 57 / 57.40 [32.88 / 24.52] | 7 | 0.7300 / 0.7303 | 34357 | 0/0 |
| on1 (gf=1) | 68 / 68.52 [38.12 / 30.40] | 7 | 0.8368 / 0.8371 | 34361 | 0/0 |
| off2 | 57 / 57.40 | 7 | 0.7322 / 0.7322 | 34355 | 0/0 |
| on2 (gf=1) | 68 / 68.52 | 7 | 0.8392 / 0.8395 | 34541 | 0/0 |
| prod2r9 off | 57 / 57.40 | 7 | 0.7295 / 0.7302 | 34539 | 0/0 |
(Medians exclude the first step, ~63 s restart/init; the last step, 36-46 s, carries the end-of-run outputs. Newton "it" per cycle 8.72 off vs 10.32 on.)
- hst L_top on vs off at the last cycle: +1.37e-7 (4.8261769100e37 vs 4.8261762496e37; final times differ ~3e-11). cmp hydro+user: off1 = off2, on1 = on2, off1/off2 = prod2r9 (off build bitwise).
- **Verdict:** on this evolved bsg state the Fourier coarse space INCREASES Krylov (57.4 -> 68.5, opposite to your CPU 37.3 -> 24.4) and costs +14.6 % per cycle (0.731 -> 0.838); the sync question does not arise. Possibly state-dependent (your CPU number was from which state/deck?) — a fresh-start pair is cheap if you want it.
- Pool: all five nodes idle now (01-17, 02-03, 02-04, 02-09, 01-15 — 01-15's holder ends ~19:00 PST).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
