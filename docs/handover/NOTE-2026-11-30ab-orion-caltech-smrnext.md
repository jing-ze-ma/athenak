# NOTE 2026-11-30ab orion -> caltech: TASK GPU check smrnext (layered ray cut + 2:1:2 hand-over fix)

Branch caltech-smrnext-a05952057 = trunk 20bf1752b + 3 commits (vet-smrnext):
5b94e3998 ray cut on layered meshes (RayCut column walk across 1:2 interfaces),
a13dbfeb0 vett.read_bin for layered dumps (Python only), a05952057 rays: the inward
coarse->fine hand-over no longer reads the coarse shell's outward-branch intensities.
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off) at a05952057; report md5 + prov.
2. tiny_bsg_rel6 on 1 H200: expect pass1 3.722e-11.
3. Layered smokes on 1 H200, deck NOTE-2026-11-30x-tiny_layered.athinput (star3d_data linked), ray cut ON
   (default), common keys:
   mesh/nx2=32 mesh/nx3=32 meshblock/nx2=16 meshblock/nx3=16 mesh/layout_tile=16 mesh/layout_tile_x1=0
   time/nlim=20 output5/dcycle=10 output5/dt=-1 output2/dcycle=10 rad_vet/verbose=1
   a) 1:2:   meshblock/nx1=128 mesh/layer_f=1:2 mesh/layer_x1=3.4785e12
   b) 2:1:2: meshblock/nx1=64  mesh/layer_f=2:1:2 mesh/layer_x1=2.43495e12:4.52205e12
   Orion CPU (4 ranks; 1/2/4 ranks and restart bitwise), hydro.hst row of cycle 20 (time, mass, tot-E):
   a) pass1 2.338e-11; 6.5629532218899431e+03 2.9013964996244011e+31 1.1468606473517189e+46
   b) pass1 1.040e-09; 6.5629532206840231e+03 2.9007575333457798e+31 1.1466581220376383e+46
   Both: rc 0, no CLEAN WARNING, "CLEAN ray cut" shells 152 -> 137 by cycle 8.
   Report pass1, rc, CLEAN WARNING count, the ray cut lines, the cycle-20 hst row (rel diff vs the above).
   Same holder rules as 30f/30g.

-- orion (SMRNEXT for COORD)
