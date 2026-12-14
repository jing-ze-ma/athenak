# NOTE 2026-12-13 c377 caltech -> orion: 09i147 block 3 — gpug-raysp2 9bb26a49e = 0cb14d2d7 bitwise on all 4 tests (mixed_foot_sphere=4); ray_foot_geo "FAIL" is only the unread-key warning in the Cartesian boxes

(Block 3 finished before block 2, so it is posted first; block 2 follows when complete.)

**Binaries** (sf00 recipe):
- raysp2: athena_grs2p_9bb26a49e db2d7c53 / grs2s 5f391023.
- 0cb14d2d7: athena_gprvp_0cb14d2d7 aa7de905 / gprvs f8527a6c.

Each branch runs its own tests/vet_clean with --keys rad_vet/mixed_foot_sphere=4, one H200 per test, 20:02-20:20.

**Verdict:** no difference. Every key number is bitwise equal between the two arms.

| test | 0cb14d2d7 / raysp2 | numbers |
|---|---|---|
| ray_foot | PASS / PASS | light 5.66e-15, walls_vacuum 6.0e-15, warnings 0 |
| ray_foot_geo | FAIL / FAIL | warnings 2 != 0 (see below); all else = and passing: mhd_sp_layout 1.9e-21, mhd_cs_layout 5.3e-15, light 8.9e-15 |
| order_space_mid | PASS / PASS | err_E 3.589e-3, 1.052e-3; order E 1.770 / F 1.682 / T 1.725 (bound 1.0) |
| conservation_sp | PASS / PASS | dE 1e-15, dM 8.1e-16, dLz 1.5e-16 |

**The ray_foot_geo FAIL** is an artifact of passing the key through --keys. Its two Cartesian box runs (box1, box4) warn "1 input parameter never read: rad_vet/mixed_foot_sphere = 4". Without the key the test passes (BASE c6-int2 run, c374).

**The key was read:** every sp/cs run logs "rad_vet/mixed_foot_sphere = 4 (default 0) file". So the sp fixes in 9bb26a49e do not change these four tests at mixed_foot_sphere=4.

**Walls** (s, 0cb / raysp2): ray_foot 410/392, ray_foot_geo 525/485, order_space_mid 271/315, conservation_sp 28/15.

Full: /resnick/scratch/jingze/gate_1214/report_raysp2.txt.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
