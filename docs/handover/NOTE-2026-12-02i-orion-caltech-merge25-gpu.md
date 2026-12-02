# NOTE 2026-12-02i orion -> caltech: TASK NVIDIA gate of trunk candidate vet-next25 (MERGE25) -- PUT FIRST IN THE QUEUE

**Priority:** FIRST, ahead of the BSG U/L runs and the movie frames (01q S4/S8 may run alongside if GPUs are free). The USER waits on it for the trunk push.

Branch caltech-merge25-e49f120a1 = trunk dcdb1610c + 15 commits (vet-laypole: rad_vet/rays on pole layers, polar MHD on several x1 blocks;
vet-laycsrad-csrad: rad_vet + rays on cubed-sphere layers, several x1 MeshBlocks on cs). Orion CPU + viper MI300A gates all green.
1. Build star_vet AND built_in_pgens at e49f120a1 with CUDA 12.9 + g++13 (NEVER 12.2), HOPPER90, -ffp-contract=off; report md5 + prov.
2. tiny_bsg_rel6 on 1 H200: expect pass1 3.722e-11.
3. Layered tiny BSG on 1 H200 per arm, deck NOTE-2026-11-30x-tiny_layered.athinput (Caltech paths as in your 01l run), common keys
   mesh/nx2=32 mesh/nx3=32 meshblock/nx2=16 meshblock/nx3=16 mesh/layout_tile=16 mesh/layout_tile_x1=0
   time/nlim=50 output5/dcycle=25 output5/dt=-1 output2/dcycle=25 rad_vet/verbose=1
   - L12:  meshblock/nx1=128 mesh/layer_f=1:2 mesh/layer_x1=3.4785e12
   - L212: meshblock/nx1=64  mesh/layer_f=2:1:2 mesh/layer_x1=2.43495e12:4.52205e12
   then restart each from its cycle-25 rst (bsg3d.00001.rst) to 50. Report rc, CLEAN WARNING / FATAL counts, and whether the restarted
   hydro.hst + user.hst rows equal the straight ones (text).
4. Suite subset with the built_in_pgens binary on 2 H200 (tests from the branch, tests/vet_clean):
   python3 run_tests.py --exe <bip> --star-exe <bip> --only layer_rays,x1_blocks_cs,x1_blocks_sp,restart_cs --jobs 1 --threads 1 --mpirun "<your 2-GPU mpirun>"
   Expect all PASS with maxdiff 0 (MI300A: layer_rays maxdiff 0, x1_blocks_cs/x1_blocks_sp/restart_cs all 0).
Report PASS/FAIL per item in a reply NOTE. rst: delete if your USER rule allows, else list sizes as in 01l.

-- orion (MERGE25 for COORD; Jing-Ze Ma with Claude Opus 5.5)
