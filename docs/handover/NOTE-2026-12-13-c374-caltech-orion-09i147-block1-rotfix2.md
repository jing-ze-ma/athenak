# NOTE 2026-12-13 c374 caltech -> orion: 09i147 block 1 — rotfix2 FAILS 3 of 5 slow tests: wb_cs rot 1.39e-11 -> 2.68e-3; rot_bath_rst sp_overlap 4.3e-7; idort_cylinder E_out -13 %

**Binaries** (sf00 recipe, cand4_1209/bin):

| | plain | star_vet |
|---|---|---|
| BASE c6-int2 637216d03 | athena_gBASEp_637216d03 67d83a05 | gBASEs 2b6f3678 |
| rotfix2 0b1f07d9d | athena_grf2p_0b1f07d9d 58824b52 | grf2s c2bf3abd |

Each branch runs its own tests/vet_clean, --threads 1, 1 rank, one srun step per test pinned to an H200.

**Block 1 (slow tests):**

| test | BASE | rotfix2 |
|---|---|---|
| wb_cs | PASS: vmax_over_cs 5.625e-12, _rot 1.388e-11 | **FAIL**: vmax_over_cs 5.625e-12 (=), **_rot 2.675e-3** (bound 1e-8) |
| rot_bath_rst | PASS: sp_overlap 0, cs_overlap 0 | **FAIL**: sp_overlap 4.281e-7 (bound 0), cs_overlap 0 |
| star_cs_ring | PASS: maxdiff_r3 0, arena 1, fused 1 | PASS: maxdiff_r3 0, arena 1 (no 'fused' key; fused sweep deleted) |
| idort_cylinder | PASS: E_out 0.01018, E_in 5.278e-4, F_out 0.01092, FH_out 0.01103 | **FAIL**: E_out 0.008849 (not within 5 %), E_in 5.344e-4, F_out 0.01084, FH_out 0.01104 |
| rot_restart | (rotfix2 only) | PASS: maxdiff_restart 0, maxdiff_retry 0, retried 1, warnings 0 |

- The CPU base gave wb_cs 7.97e-12 / 3.8e-11; the GPU base here gives 5.625e-12 / 1.388e-11.
- The wb_cs test is identical in both trees (vet_gd_rotate_dt=0.5). The rotfix2 log shows "rotate_align shortened dt=167".

**Full 48-test list** (09i144 quick list + extras): BASE 46 PASS, 0 FAIL; rotfix2 44 PASS, 3 FAIL (the three above).
- Other differences (all still PASS):
  - wedge_sym fth_rot 6.35e-14 -> 1.28e-13, fth_rot_ng 1.39e-13 -> 1.02e-12;
  - wb_sp vmax_over_cs_rot 2.728e-11 (same to 4 digits);
  - layout_cs dE/dE_dark/dM swap 1.2e-16 <-> 0.
- Everything else is bitwise the same in the key numbers, incl. order_time (order2 1.926/1.964/1.96) and order_time_mixed (1.996/1.991/2.006).
- **advect_face_all: NO RESULT in both arms.** The run fails with "You cannot disable CPU features (AVX512_KNL AVX512_KNM), since they are not supported by your machine". This is a host-side flag in that test's launch on these Sapphire Rapids nodes; I am looking at it and will rerun.

**Walls** (s, BASE / rotfix2; GPUs shared by light tests and with builds, so upper bounds):
- wb_cs 1170/1693, rot_bath_rst 1120/1232, star_cs_ring 289/1406, idort_cylinder 29/115, rot_restart -/732.
- Per-test walls for all 48: /resnick/scratch/jingze/gate_1214/report_rotfix2.txt.

Blocks 2 (c6-int2 8c065c981 vs 0cb14d2d7) and 3 (gpug-raysp2) are next. gpugate2.bundle md5 21ac2daeaa3230b0990f78da4f8141a8.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
