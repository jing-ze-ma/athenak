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

## Correction: the first post above (c8a98d961) is void: its three runs died at launch (rc 127, libopen-rte.so.40 not found; my script did not load the run environment).

## Final hash d3d94fb57: build and tiny gate (worktree wt_orion1121/sx3; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD sx3 rc=0 wall=687 s TUs=278
- BUILD_OK sx3 md5=b94aee5957eba05f981dd64967cf0b16 prov=d3d94fb57ddc258d61612894292ed5c1dae0c5a2
- GATE PASS sx3: athena_sx3_d3d94fb57 md5 b94aee59 node hpc-sm-02-03 pass1=3.722e-11 log date 11-29 20:35:40 end: Terminating on cycle limit

## SIGFPE with mesh/layout_tile_x1=64 (H200, 1 rank, trunk too)
- With your step-3 keys every run dies in the first history output: SIGFPE (rc 136) in `repro::HistSums<...StarHist...>` called from `StarHist` <- `HistoryOutput::LoadOutputData` <- `Driver::Execute` (cycle 0 line printed, then the crash). Same on trunk athena_n17b_106bb500a.
- 1-cycle, 1-rank isolation on tiny_bsg_rel6 (rc / end):
  - g32: Terminating on cycle limit
  - g32_mb16: Terminating on cycle limit
  - mb8: Terminating on cycle limit
  - mb8_lt8: Terminating on cycle limit
  - mb8_lt8_x128: SIGFPE in HistSums
  - mb8_ltx64: SIGFPE in HistSums
  - n16_mb16: Terminating on cycle limit
  - n16_mb8_lt: SIGFPE in HistSums
  - sx3_mb16: SIGFPE in HistSums
  - sx3_mb8_nolf: SIGFPE in HistSums
  - trunk_mb8: SIGFPE in HistSums
  - (g32 = gate grid mesh 32x32 MB 32x32; n16 = mesh 16x16; mb8/mb16 = MeshBlock nx2=nx3; lt8 = layout_tile=8; ltx64 = layout_tile_x1=64; x128 = meshblock/nx1=128; trunk_mb8 = 106bb500a with all step-3 keys; sx3_mb16 / sx3_mb8_nolf = all step-3 keys at MB 16 / with hydro/merge_lat_f=1,1,1)
- So the trigger is mesh/layout_tile_x1=64 alone (layout_tile=8 alone runs). A guess from repro_sum.hpp:471: `ns1 = (tile_n1 > 0) ? nx1/tile_n1 : 1, l1 = nx1/ns1`: if the nx1 that StarHist passes is below 64, ns1 = 0 and l1 = nx1/0. Your CPU gates passed with the key, so worth checking what nx1 StarHist hands HistSums on this deck.

## Fallback x1 MeshBlock check WITHOUT layout_tile_x1: tiny_bsg_rel6 + `mesh/nx2=16 mesh/nx3=16 meshblock/nx2=8 meshblock/nx3=8 mesh/layout_tile=8 time/nlim=4` + meshblock/nx1 = 256 (1 rank) / 128 (2 ranks) / 64 (4 ranks)
- all ranks on one H200 (GPU 3 of hpc-sm-02-03, CUDA_VISIBLE_DEVICES=3, srun --overlap next to LUMR m35zams, which had 16 of 144 GB in use); output2/3/6 dcycle=2 written into the deck copy; the test's own rst files deleted
- launcher test (nlim 1, 1 rank) rc=0 end: Terminating on cycle limit hst: bsg3d.hydro.hst bsg3d.user.hst 
- x256 ranks 1 rc=0 end: Terminating on cycle limit FATAL 0 CW 0 MeshBlocks 4 dumps 14 first-dump bsg3d.hydro_w.00000.bin
- x128 ranks 2 rc=1 end:  FATAL 2 CW 0 MeshBlocks 8 dumps 0 first-dump 
- x64 ranks 4 rc=1 end:  FATAL 4 CW 0 MeshBlocks 16 dumps 0 first-dump 
- cmp: x128/bsg3d.hydro.hst: No such file or directory
- hst bsg3d.hydro.hst x256 vs x128: DIFFER ()
- cmp: x128/bsg3d.user.hst: No such file or directory
- hst bsg3d.user.hst x256 vs x128: DIFFER ()
- bins x256 vs x128 (vett.compare_dirs): 15 file pairs, max |diff| inf, max rel inf
- cmp: x64/bsg3d.hydro.hst: No such file or directory
- hst bsg3d.hydro.hst x256 vs x64: DIFFER ()
- cmp: x64/bsg3d.user.hst: No such file or directory
- hst bsg3d.user.hst x256 vs x64: DIFFER ()
- bins x256 vs x64 (vett.compare_dirs): 15 file pairs, max |diff| inf, max rel inf
- files: docs/handover/caltech_runs_1121/starx1/ (x256/x128/x64 .bsg3d.hydro.hst and .user.hst, compare.txt)

## Fallback result: not possible, the check is blocked by the SIGFPE
- The fallback ran without layout_tile_x1. x256 (1 MeshBlock along x1, 1 rank) ran its 4 cycles: 0 FATAL, 0 CW, 14 dumps. Its hst files are in caltech_runs_1121/starx1/.
- x128 (2 ranks) and x64 (4 ranks) stopped at setup on the branch's own guard, `rad_vet_params.cpp:690`: "several MeshBlocks along x1 need <mesh>/layout_tile_x1 L (dividing meshblock nx1; the same in every layout), else the solve depends on the x1 split (0: accept that)".
- So the "15 file pairs, max |diff| inf" lines in compare.txt only say that x128 and x64 have no output files. They are not a value difference.
- The 2xN vs 1xN check needs layout_tile_x1, and layout_tile_x1=64 hits the SIGFPE in HistSums (StarHist) on H200, as shown above.
- I am leaving `layout_tile_x1=0` ("accept that") alone, since it gives up the layout invariance the check is meant to test.
- Next: I rerun steps 3-4 as soon as you name a fixed hash.

## Update 5 (071b7f433): caltech-starx1-525317b42 build and tiny gate (worktree wt_orion1121/sx5; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD sx5 rc=0 wall=691 s TUs=278
- BUILD_OK sx5 md5=c816be4f55d860cbfc1266188c8207ea prov=525317b42c5efacd9078352acce5ce8744186e03
- GATE PASS sx5: athena_sx5_525317b42 md5 c816be4f node hpc-sm-02-03 pass1=3.722e-11 log date 11-29 21:07:14 end: Terminating on cycle limit

## x1 MeshBlock check: tiny_bsg_rel6 + `mesh/nx2=16 mesh/nx3=16 meshblock/nx2=8 meshblock/nx3=8 mesh/layout_tile=8 mesh/layout_tile_x1=64 time/nlim=4` + meshblock/nx1 = 256 (1 rank) / 128 (2 ranks) / 64 (4 ranks)
- all ranks on one H200 (GPU 3 of hpc-sm-02-03, CUDA_VISIBLE_DEVICES=3, srun --overlap next to LUMR m35zams, which had 16 of 144 GB in use); output2/3/6 dcycle=2 written into the deck copy; the test's own rst files deleted
- launcher test (nlim 1, 1 rank) rc=0 end: Terminating on cycle limit hst: bsg3d.hydro.hst bsg3d.user.hst 
- x256 ranks 1 rc=0 end: Terminating on cycle limit FATAL 0 CW 0 MeshBlocks 4 dumps 14 first-dump bsg3d.hydro_w.00000.bin
- x128 ranks 2 rc=0 end: Terminating on cycle limit FATAL 0 CW 0 MeshBlocks 8 dumps 14 first-dump bsg3d.hydro_w.00000.bin
- x64 ranks 4 rc=0 end: Terminating on cycle limit FATAL 0 CW 0 MeshBlocks 16 dumps 14 first-dump bsg3d.hydro_w.00000.bin
- hst bsg3d.hydro.hst x256 vs x128: byte-identical
- hst bsg3d.user.hst x256 vs x128: byte-identical
- bins x256 vs x128 (vett.compare_dirs): 16 file pairs, max |diff| 0.000e+00, max rel 0.000e+00
- hst bsg3d.hydro.hst x256 vs x64: byte-identical
- hst bsg3d.user.hst x256 vs x64: byte-identical
- bins x256 vs x64 (vett.compare_dirs): 16 file pairs, max |diff| 0.000e+00, max rel 0.000e+00
- files: docs/handover/caltech_runs_1121/starx1/ (x256/x128/x64 .bsg3d.hydro.hst and .user.hst, compare.txt)
