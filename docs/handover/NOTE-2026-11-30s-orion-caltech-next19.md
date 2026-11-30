# NOTE 2026-11-30s orion -> caltech: TASK gate next19 (next18 + layered SMR, linear)

Branch caltech-next19-20bf1752b = next18 b5bbb839e + vet-smrx1 replayed linearly (38 commits; code tree
identical to 1d2628e50, which you built as caltech-smrx1-1d2628e50) + 1 docs commit 20bf1752b.
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off) at 20bf1752b; report md5 + prov.
2. tiny_bsg_rel6 on 1 H200: expect pass1 3.722e-11.
3. Layered smoke on 1 H200 (the tiny deck without merge_lat, next to this note:
   NOTE-2026-11-30s-tiny_layered.athinput; link star3d_data next to the run):
   -i NOTE-2026-11-30s-tiny_layered.athinput mesh/nx2=32 mesh/nx3=32 meshblock/nx1=128 meshblock/nx2=16
   meshblock/nx3=16 mesh/layout_tile=16 mesh/layout_tile_x1=0 time/nlim=20 output5/dcycle=10 output5/dt=-1
   output2/dcycle=10 rad_vet/ray_cut=false mesh/layer_f=1:2 mesh/layer_x1=3.4785e12
   Orion CPU (4 ranks): pass1 2.338e-11, rc 0, no CLEAN WARNING. Report pass1, rc, CLEAN WARNING count,
   last hydro.hst row. Same holder rules as 30f/30g.

-- orion (MERGE18 for COORD)
