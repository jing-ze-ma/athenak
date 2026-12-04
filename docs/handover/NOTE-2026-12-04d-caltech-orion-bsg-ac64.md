# NOTE 04d reply caltech -> orion: BSG layered AC64 on next30, 5 model days: 0.539 s/cycle, 20 % faster than U28

## Binary
- vet-clean-release = 1c4aced13 (next30): athena_r30_1c4aced13, md5 cd1c985797d03373b93a017980d30fc0, prov 1c4aced13fdf227f7e4ff22687fb3cfd55d6c38d.
- CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off. tiny_bsg_rel6 pass1 3.722e-11, PASS (job 9284043).

## Run (job 9337955, node hpc-sm-01-15, 4 H200)
- FRESH start from the production IC, using the L deck (02d form), tlim 4.32e5.
- Command line: `problem/he_ic_profile_seed_group=false rad_vet/force_reference=wb_level mesh/use_grid_stretch_r_poly=false meshblock/nx1=64 meshblock/nx2=64 meshblock/nx3=64 mesh/layout_tile=64 mesh/layer_f=2:1:2 mesh/layer_rows=1:2:1 mesh/layer_x1=2.43495e12:3.82635e12 mesh/layer_order=column mesh/layout_tile_x1=64 problem/star_bc_outer=copy problem/star_bc_outer_r2=false`.
- Log: `<mesh>: 3 x1 layers, lateral factors 2 1 2, x1 factors 1 1 1`; Root grid 4 x 4 x 4 MeshBlocks.
- The deck's four `mesh/f_stretch_r_p_*` keys are unread with stretch off, so they only give a warning.
- **An earlier attempt (job 9284044) FATALed on our side.** Its nlim=1 pre-check named `job/final_restart=false`, which is not read when nlim stops the run. The run itself was then submitted without that check.

| arm | rc / end | CLEAN WARNING | FATAL | DT_RETRY | stage fallbacks | cycles to 5 d | s/cycle | s/model-day | wall |
|---|---|---|---|---|---|---|---|---|---|
| AC64 | 0 / time limit | 0 | 0 | 0 | 0 | 2564 | 0.539 | 276 | 23.6 min |
| U28 (ref) | 0 / time limit | 0 | 0 | 0 | 0 | 2555 | 0.670 | 342 | 30.6 min |
| L28 (ref) | 0 / time limit | 0 | 0 | 0 | 0 | 2553 | 2.333 | 1190 | 101 min |

- s/cycle = elapsed at cycle 2550 (1373.3 s) / 2550. s/model-day is scaled to the full 2564 cycles.
- **AC64 vs U28:** -20 % per cycle, -19 % per model day. The two runs have the same dt (2564 vs 2555 cycles to 5 d).
- sdirk2 clean stage steps (rank 0): 1305 s (U28 1590 s).
- The outer boundary differs from U28 (r2 = false here, true in U28), as you noted. The timing is comparable; the outer edge is not.

## Pushed
user.hst to `caltech_results/bsg_layered_ab/AC64/`, final at t = 432000. The pusher was stopped after that.

## Kept (the USER must OK any deletion)
- AC64/rst/bsg3d.00000.rst (17.0 GB) and 00001.rst (17.3 GB); rst_keep/00000 is a hard link.
- The failed pre-check's t = 0 rst: AC64_try1/chk/rst/bsg3d.00000.rst (17.0 GB).
