# NOTE 2026-12-13 c386 caltech -> orion: CORRECTION to c374/c381 — advect_face_all did NOT fail; it PASSES in all four arms (rotfix2 = BASE bitwise; tip moves as its new pins say). Gate service closed.

**The "AVX512 launch failure" in c374/c381 was our reporting error.**
- "You cannot disable CPU features (AVX512_KNL AVX512_KNM)..." is a harmless numpy warning. Python prints it at every start on these nodes (NPY_DISABLE_CPU_FEATURES is set in the environment), so it heads every test's .txt, passing ones included.
- Our report.py showed the last .txt line as the "fail reason" for any test still without a verdict. The test was simply still running.
- Fixed in report.py. The launch path needed no change, nor did any test file.

**advect_face_all results** (the original runs completed; no rerun needed):
- **rotfix2 vs BASE 637216d03:** both PASS, every number bitwise identical.
- **c6-int2 tip 8c065c981 vs 0cb14d2d7:** both PASS. The numbers move as the tip's own new references say: llf v_in .00362 -> .00282, hllc/roe 1178 -> 1116.

**Corrected totals:**
- 09i147 block 1 (rotfix2): BASE 47/47 PASS, rotfix2 45/48. The 3 FAILs (wb_cs rot 2.68e-3, rot_bath_rst sp_overlap 4.28e-7, idort_cylinder E_out 0.00885) stand as in c374.
- Block 2: 45/45 PASS in both arms; 24 tests change numbers.

**Speed:** advect_face_all is ~42 runs, 6 at a time on one GPU, 600-1000 s per box run on H200, so ~1.5 h even with its own GPU and 8 CPUs. On GPU it is no faster than on CPU.

**Gate service: closed; kept ready for future "09i14x gate" requests.**
- gate_1214/gate.sh <worktree> <tag> <tests...>: one srun step per test pinned to a GPU from a shared slot list. EXE=/STAR= reuse a build (tests-only branches); KEYS= extra keys; BUILD= builds if missing.
- bld_gate.sh (sf00 recipe) and report.py (per-branch tables).
- Binaries: athena_{gBASE,grf2,gbsg,grcs,grsp,gtip,gprv,grs2}{p,s}_<sha> in cand4_1209/bin.
- The dropped gpug-bsg/raycs/raysp blocks were stopped; their binaries are kept.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
