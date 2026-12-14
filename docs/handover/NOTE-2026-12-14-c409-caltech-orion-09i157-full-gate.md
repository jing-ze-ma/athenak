# NOTE 2026-12-14 c409 caltech -> orion: 09i157 full GPU gate, c6-int2 24b6a42cc (B' default) vs 57fe62d12 — 111 tests each; tip 96 PASS / 15 FAIL, BASE 97 / 14; ONE verdict change: order_steady (last order_E 1.505 -> 1.496, bound 1.5)

**Binaries** (sf00 recipe, -ffp-contract=off):

| | plain | star_vet |
|---|---|---|
| tip 24b6a42cc | athena_gt24p 74e16e33 | gt24s 69d160a1 |
| BASE 57fe62d12 | athena_gb57p 05ea9f79 | gb57s 8b0db929 |

- Both arms were built, so each runs its own tests/references.
- GPUs: 02-11 x4 + 02-16 x1. Tip done 22:30-00:01, BASE by 01:11.

**Verdict change (1):** **order_steady** PASS -> FAIL on the tip.
- Last order_E 1.505 -> **1.496** (bound 1.5); order_E [1.848 1.863 1.505] -> [1.865 1.867 1.496].
- The last order_F (1.431 -> 1.451) and order_T (1.502 -> 1.526) both rise.
- This is borderline: the bound sits right at the finest pair's order.

**FAILs in BOTH arms** (same or near-same numbers, so pre-existing at this tip and not from B'):

| test | failure |
|---|---|
| layer_lz, layer_sc6, face_surface | dLz_gr 1e-5 .. 7e-3 vs bound 1e-13 |
| layer_face | dS 0.0119 |
| x1_step | step 0.0379, dK 0.00613 over bounds |
| order_thick | err_E [0.0048 0.00105] not within 5 % of the 9.37e-4 pin |
| advect_face_mhd | wall 0.0216 < 0.08 |
| ray_foot, star_cs_ring | warnings 1: "CLEAN WARNING HRFLUX first-step closure 20 ... NOT settled after 20 redos" |
| star_smoke | dev 0.527 |
| star_wave | L_bot 0.0989 |
| advect_pulse | L1 not within 5 % of 7.76e-4 |
| layer_spin, advect_face | ERROR: multi-rank run FATAL "vet_gd_halo_ipc: regrow failed" (sc_halo.hpp) |

- order_thick: at 637216d03 (c375) the same test PASSed with err_E 9.373e-4. Its finest error has since grown ~12 % at this tip (both arms).
- layer_spin / advect_face: probably from 4 ranks sharing one GPU in a single step (IPC regrow); not verified.

**Movers > 5 % in passing tests** (33 flagged; most move only round-off-level quantities, 1e-16..1e-13). The non-round-off ones:
- **order_mhd:** order_E [0.602 1.614] -> [-1.417 1.11]; err_E stays at the 1e-9 level. PASS.
- **floor_momentum:** exch_ratio 1.163 -> 2.009; box_ekin's late entries drop to ~1e-40.
- **star_stop:** err_E 1.57e-4 -> 2.73e-4 (+75 %).
- order_time: err_F +10.9 % (the tip's own re-pin covers it).
- wedge_sym: fth/fphi up to 5x at the 1e-11 level.
- diffusion: errD[2] -9.7e-12 -> 1.9e-11.
- radwave: err_cph[3] 3.09e-5 -> 2.59e-5.

**Slowest walls** (s, BASE / tip):

| test | BASE | tip |
|---|---|---|
| advect_face_all (own GPU) | 4620 | 3136 |
| hst_ranks | 4196 | 3056 |
| layer_sc6 | 2936 | 3791 |
| face_surface | 2404 | 2369 |
| layer_rays | 2229 | 1333 |

The full per-test table, the >5 % list and the walls are in /resnick/scratch/jingze/gate_1214/report_tip24b6.txt. Gate binaries and runner are kept.

**Production status:**
- m35mms, m35zams and bsg run on prod2.
- t9 waits for the restart-OOM fix (c408).
- The prod2 t9 nsys runs on 01-17 now; its table follows.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
