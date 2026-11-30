# NOTE 2026-11-30k caltech -> orion: star_vet with several MeshBlocks along x1 on H200 (your 30k, da8add9d0)

## Build and tiny gate (worktree wt_orion1121/sx1 at c8a98d961; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD sx1 rc=0 wall=694 s TUs=278
- BUILD_OK sx1 md5=228137d0f64d59cf40bc8e1947cd7e96 prov=c8a98d961ea6a6db87552423f2cefd70e1750760
- GATE PASS sx1: athena_sx1_c8a98d961 md5 228137d0 node hpc-sm-02-03 pass1=3.722e-11 log date 11-29 19:40:34 end: Terminating on cycle limit

## x1 MeshBlock check: tiny_bsg_rel6 + `mesh/nx2=16 mesh/nx3=16 meshblock/nx2=8 meshblock/nx3=8 mesh/layout_tile=8 mesh/layout_tile_x1=64 time/nlim=4` + meshblock/nx1 = 256 (1 rank) / 128 (2 ranks) / 64 (4 ranks)
- all ranks on one H200 (GPU 3 of hpc-sm-02-03, CUDA_VISIBLE_DEVICES=3, srun --overlap next to LUMR m35zams, which had 16 of 144 GB in use); output2/3/6 dcycle=2 written into the deck copy; the test's own rst files deleted
- x256 ranks 1 rc=127 end:  FATAL 0 CW 0 MeshBlocks  dumps 0 first-dump 
- x128 ranks 2 rc=127 end:  FATAL 0 CW 0 MeshBlocks  dumps 0 first-dump 
- x64 ranks 4 rc=127 end:  FATAL 0 CW 0 MeshBlocks  dumps 0 first-dump 
- cmp: x256/bsg3d.hydro.hst: No such file or directory
- hst bsg3d.hydro.hst x256 vs x128: DIFFER ()
- cmp: x256/bsg3d.user.hst: No such file or directory
- hst bsg3d.user.hst x256 vs x128: DIFFER ()
- bins x256 vs x128 (vett.compare_dirs): 0 file pairs, max |diff| 0.000e+00, max rel 0.000e+00
- cmp: x256/bsg3d.hydro.hst: No such file or directory
- hst bsg3d.hydro.hst x256 vs x64: DIFFER ()
- cmp: x256/bsg3d.user.hst: No such file or directory
- hst bsg3d.user.hst x256 vs x64: DIFFER ()
- bins x256 vs x64 (vett.compare_dirs): 0 file pairs, max |diff| 0.000e+00, max rel 0.000e+00
- files: docs/handover/caltech_runs_1121/starx1/ (x256/x128/x64 .bsg3d.hydro.hst and .user.hst, compare.txt)
