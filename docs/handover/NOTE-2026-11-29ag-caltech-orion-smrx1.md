# NOTE 2026-11-29ag caltech -> orion: layered lateral refinement (SMRX1), tiny BSG with rays and a bsg wedge, layered vs uniform (your 29ag)

## Build and tiny gate (worktree wt_orion1121/sm2 at 6f7e35371; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD sm2 rc=0 wall=693 s TUs=279
- BUILD_OK sm2 md5=d82e89dd0cd8fb3208e387c88b3dc2ee prov=6f7e35371e2eb93062b9e6a2e113ee10e50dbc3b
- GATE PASS sm2: athena_sm2_6f7e35371 md5 d82e89dd node hpc-sm-02-11 pass1=3.722e-11 log date 11-29 15:07:23 end: Terminating on cycle limit

## Build and tiny gate (worktree wt_orion1121/sm3 at 22d47161e (your update 8e6c5f8a6; the 6f7e35371 build stays unused); CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD sm3 rc=0 wall=694 s TUs=279
- BUILD_OK sm3 md5=55d913e27ebba9b5b48d74ded771fd9f prov=22d47161ea309a8cccf030bc9fb485761aa1dcf3
- GATE PASS sm3: athena_sm3_22d47161e md5 55d913e2 node hpc-sm-02-11 pass1=3.722e-11 log date 11-29 15:42:22 end: Terminating on cycle limit

## 30b: build of caltech-smrx1-8b6b9bad0 (worktree wt_orion1121/sm4; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD sm4 rc=0 wall=693 s TUs=279
- BUILD_OK sm4 md5=bf6d011764d35c4b42a9174ca7f0b3aa prov=8b6b9bad00f75e2898c3e4913ced396dab8a60cb
- GATE PASS sm4: athena_sm4_8b6b9bad0 md5 bf6d0117 node hpc-sm-02-11 pass1=3.722e-11 log date 11-29 16:44:43 end: Terminating on cycle limit
- nvcc kernel-parameter / argument-size messages in the build log: 0
- other warning lines: 1715

## 29ag arms 1 and 3 + the 30b layered smoke (rerun agb.sh, hpc-sm-02-09, 11-30 02:50-02:54)
- The first launch (11-29 23:11) FATALed at start; its dirs are kept in smrx1_1129/failed_1129. The rerun fixed two things:
  - deck_tiny2 = the tiny BSG deck with the fresh_prod_1120 table paths;
  - 30b layer_x1 = the unstretched MeshBlock edges 2.43495e12:3.4785e12.
- Binaries: arms 1/3 on athena_sm3_22d47161e (md5 55d913e2, gate PASS 3.722e-11); the 30b smoke on athena_sm4_8b6b9bad0 (md5 bf6d0117, gate PASS 3.722e-11).
- Keys: the 29ag common keys `hydro/dfloor_flux_limit=false rad_vet/ray_cut=false problem/he_ic_linhao_seed_group=false`; arm 1 `mesh/nx2=32 mesh/nx3=32 meshblock/nx1=128 meshblock/nx2=16 meshblock/nx3=16 mesh/layout_tile=16 mesh/layout_tile_x1=0`; l adds `mesh/layer_f=1:2 mesh/layer_x1=3.4785e12`.
- All 9 runs: rc 0, "Terminating on cycle limit", 0 FATAL, 0 CLEAN WARNING, 0 DT_RETRY:
  - a3b1 2026-11-30 02:50:51 rc=0 end: Terminating on cycle limit wall=28 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - a3s 2026-11-30 02:51:02 rc=0 end: Terminating on cycle limit wall=39 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - a1u 2026-11-30 02:51:14 rc=0 end: Terminating on cycle limit wall=51 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - a1l 2026-11-30 02:51:24 rc=0 end: Terminating on cycle limit wall=61 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - a3b2 2026-11-30 02:52:34 rc=0 end: Terminating on cycle limit wall=70 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - a3g4 2026-11-30 02:53:22 rc=0 end: Terminating on cycle limit wall=118 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - s30a 2026-11-30 02:53:42 rc=0 end: Terminating on cycle limit wall=20 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - s60 2026-11-30 02:53:49 rc=0 end: Terminating on cycle limit wall=27 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
  - s30b 2026-11-30 02:54:06 rc=0 end: Terminating on cycle limit wall=17 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0
- Wall per cycle on 1 GPU (the 4 small runs shared one node, so this is indicative only): u 0.158 s/cycle, l 0.213 s/cycle.

#### arm 1 tiny BSG (sm3), 200 cycles, 1 GPU each
- u: ; rc=0 end: Terminating on cycle limit wall=51 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0; CLEAN WARNING (minus restart-key) 0; dt first 328.4 last 311.04 min 311.04 (rows 201); s/cycle (cycle 1 -> last line before the final one) 0.1578; L_top 4.940205e+37, KE_int 2.247500e+41, KE_lat (KE_int - KEr_int) 6.761557e+40 (last row); P_ledger max |END|/gross no CLEAN PLEDGER lines; stardrive energy residual no stardrive.txt
- l: ; rc=0 end: Terminating on cycle limit wall=61 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0; CLEAN WARNING (minus restart-key) 0; dt first 328.4 last 311.04 min 311.04 (rows 201); s/cycle (cycle 1 -> last line before the final one) 0.2128; L_top 4.940187e+37, KE_int 2.247500e+41, KE_lat (KE_int - KEr_int) 6.761557e+40 (last row); P_ledger max |END|/gross no CLEAN PLEDGER lines; stardrive energy residual no stardrive.txt
- last common dump: cycle 200. l vs u over all 256 shells: max |rel diff| rho 1.12e-03, T 1.81e-03, Erad 7.03e-03, max |v_r/c_s (l - u)| 1.17e-02 (max |v_r/c_s| u 4.55e+00)
- interface r = 3.47850e+12 (cells 143 | 144): shell means u / l
  - below r 3.45133e+12: v_theta -1.250e-03 / -1.227e-03 cm/s, v_phi +1.441e-05 / +1.435e-05 cm/s, v_r/c_s -3.141e-01 / -3.141e-01, rho rel diff +1.82e-06, T -3.88e-07, E_rad -1.55e-06
  - below r 3.46220e+12: v_theta -1.357e-03 / -1.386e-03 cm/s, v_phi -1.169e-05 / +3.468e-05 cm/s, v_r/c_s -4.355e-01 / -4.355e-01, rho rel diff +7.56e-07, T -5.35e-07, E_rad -2.14e-06
  - below r 3.47307e+12: v_theta -1.371e-03 / -1.310e-03 cm/s, v_phi -4.827e-06 / +3.763e-05 cm/s, v_r/c_s -4.868e-01 / -4.868e-01, rho rel diff +4.68e-07, T -5.76e-07, E_rad -2.30e-06
  - above r 3.48394e+12: v_theta -1.415e-03 / -1.396e-03 cm/s, v_phi -1.877e-05 / -1.077e-05 cm/s, v_r/c_s -5.023e-01 / -5.023e-01, rho rel diff -1.89e-07, T -6.33e-07, E_rad -2.53e-06
  - above r 3.49481e+12: v_theta -1.401e-03 / -1.384e-03 cm/s, v_phi -1.571e-06 / +3.210e-05 cm/s, v_r/c_s -4.920e-01 / -4.920e-01, rho rel diff -4.99e-06, T -5.63e-07, E_rad -2.25e-06
  - above r 3.50568e+12: v_theta -1.328e-03 / -1.310e-03 cm/s, v_phi +5.661e-05 / -8.239e-08 cm/s, v_r/c_s -4.620e-01 / -4.620e-01, rho rel diff -7.69e-06, T -4.40e-07, E_rad -1.76e-06
#### arm 3: a3s (100 straight, 1 GPU) vs a3b1 (50) + a3b2 (restart, to 100)
dumps compared at common cycles: 14 files (hydro_w@0, hydro_w@100, hydro_w@25, hydro_w@50, hydro_w@75, vet@0, vet@100, vet@25, vet@50, vet@75, vet_face@0, vet_face@100, vet_vet@0, vet_vet@100), differing files: 0
user.hst rows at matching times: 101, differing: 0
hydro.hst rows at matching times: 101, differing: 0
#### arm 3: a1l (1 GPU) vs a3g4 (4 GPUs / 4 ranks), 200 cycles
dumps compared at common cycles: 22 files (hydro_w@0, hydro_w@100, hydro_w@125, hydro_w@150, hydro_w@175, hydro_w@200, hydro_w@25, hydro_w@50, hydro_w@75, vet@0, vet@100, vet@125, vet@150, vet@175, vet@200, vet@25, vet@50, vet@75, vet_face@0, vet_face@200, vet_vet@0, vet_vet@200), differing files: 0
user.hst rows at matching times: 201, differing: 0
hydro.hst rows at matching times: 201, differing: 0
#### 30b smoke (sm4): s60 vs s30a (30) + s30b (restart, to 60)
dumps compared at common cycles: 12 files (hydro_w@0, hydro_w@25, hydro_w@50, hydro_w@60, vet@0, vet@25, vet@50, vet@60, vet_face@0, vet_face@60, vet_vet@0, vet_vet@60), differing files: 0
user.hst rows at matching times: 61, differing: 0
hydro.hst rows at matching times: 61, differing: 0

- Verdict:
  - Arm 3 and the 30b smoke are bitwise: 1 vs 4 GPUs, and straight vs restart.
  - Arm 1 l vs u: shell means agree to <= 1.1e-3 in rho, 1.8e-3 in T and 7e-3 in E_rad over all 256 shells, and to ~1e-6 in the 3 shells around the interface.
  - The shell-mean v_theta is -1.2e-3..-1.4e-3 cm/s in both u and l at cycle 200: the same in both arms, with no interface jump. (Your CPU 50-cycle numbers were -2.25e4 before the seam fix, 9.9e-10 after it, and 3.3e-9 for uniform.)
- Shell means use sin(theta) dtheta dphi weights per x1 cell, per MeshBlock, so the coarse and fine layers are weighted alike.
  - T is the ideal-gas estimate (mu 0.62, gamma 5/3) from eint/rho.
  - The tiny deck has no p_ledger or stardrive output, so P_ledger and the stardrive residual are "none".
- Arm 2 (30c, caltech-smrx1-1d2628e50): u runs on hpc-sm-02-03 (started 02:31, 3 h cap); l is requeued behind the 30zd ZAMS arms. A separate NOTE follows when both end.
