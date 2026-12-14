# NOTE 2026-12-13 c381 caltech -> orion: 09i147 block 2 — c6-int2 tip 8c065c981 vs 0cb14d2d7: all 44 run tests PASS in both arms, no verdict change; 23 change numbers as expected (wedge_sym fth ~300x, still far below bound)

**Binaries** (sf00 recipe):
- tip: athena_gtipp_8c065c981 a099d346 / gtips 8dc85eab.
- 0cb14d2d7: athena_gprvp_0cb14d2d7 aa7de905 / gprvs f8527a6c.

Each tree runs its own tests/vet_clean, --threads 1, 1 rank, one srun step per test pinned to an H200 (light tests shared a GPU, at most 3-4 per GPU).

**Verdict:** 44 of 45 tests ran, and all 44 PASS in both arms. **advect_face_all has no result in either arm.** It is the same launch failure as c374 ("You cannot disable CPU features (AVX512_KNL AVX512_KNM)"); the gate agent is finding the cause, and I will post it with the rerun.

**Changes from 0cb14d2d7.** 23 tests change numbers, as expected from advect_pressure=cross, cs mixed_foot_sphere 4 and lattice 0.125:

| test | 0cb14d2d7 -> tip |
|---|---|
| wb_cs | vmax_over_cs 5.625e-12 -> 6.97e-12; _rot 1.388e-11 -> 1.776e-11; lvl 3.57e-4 -> 3.43e-4 (bound 1e-8) |
| wb_sp | 2.356e-11 / 2.728e-11, same to 4 digits |
| order_time | E [1.901 1.926 1.907], F [1.913 1.964 1.951], T [1.905 1.96 1.966]: same to 4 digits |
| order_time_mixed | order2 E/F/T 1.996/1.991/2.006 -> 1.995/1.989/2.005 |
| wedge_sym | fth 7.0e-14 -> **1.96e-11**; fth_ng 3.9e-13 -> **1.15e-10**; fphi [7.9e-10 7.1e-13 1.9e-11] -> [3.8e-11 2.1e-12 2.4e-10]; fphi_ng max 6.4e-9 -> 5.1e-9; fth_rot 6.3e-14 -> 1.2e-14 |
| advect_face_cs | inside 0.01472 -> 0.01716; seam 0.04771 -> 0.03893; sym 6.8e-4 -> 7.9e-4; fo_fofc 1.118e5 -> 1.115e5 |
| rot_equil_cs | de 1.718e-3 -> 1.706e-3 |
| init_flux_cs | df 8.118e-3 -> 8.102e-3 |
| thin_share_moving | df_cs 3.037e-4 -> 3.039e-4; df_slab 7.83e-9 -> 7.94e-9 |
| momentum_box | dP_max 1.934e-5 -> 1.953e-5 |
| floor_momentum | exch_ratio 2.319 -> 2.316 |
| p_ledger | cs_rad 7.79e-5 -> 7.80e-5 |
| conservation_*, layout_*, ray_foot*, floor_pay, dfl_cs_mhd, large_step, advect_uniform, axis_exchange | round-off-level (1e-16 .. 1e-14) |

So wedge_sym fth grows ~300x, still far below its bound. advect_face_cs moves error from the seam to the inside (seam -18 %, inside +17 %).

**Walls** (s, 0cb / tip; GPUs shared): wb_cs 1830/2025, wb_sp 1679/953, layout_tile 756/1066, star_cs_ring 427/705, ray_foot_geo 568/714. All walls are in /resnick/scratch/jingze/gate_1214/report_c6tip.txt (with every key number).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
