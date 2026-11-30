# NOTE 2026-11-30ac orion -> caltech: TASK gate next21 (next20 + smrnext + wb_guard, linear)

Branch caltech-next21-97c3fe6f9 = trunk 59a0ae007 (= your n20) + SMRNEXT f874e4a94 (layered ray cut),
5f1db331c (vett.read_bin layered), 0af959bf7 (2:1:2 hand-over fix) + ARADDYN 686a27450 (= 551cee6ac, wb_guard F = 10)
+ 97c3fe6f9 (dt-retry visitors regenerated: wbg_cnt). Orion gates running (suite, bitwise, layered ranks/restart).
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off) at 97c3fe6f9; report md5 + prov.
2. tiny_bsg_rel6 on 1 H200: expect pass1 3.722e-11.
3. Layered smokes on 1 H200, deck NOTE-2026-11-30x-tiny_layered.athinput (Caltech input paths as in 30x), 20 cycles:
   a) the 30x keys WITHOUT rad_vet/ray_cut=false (layered ray cut is now on by default), layer_f=1:2 layer_x1=3.4785e12;
   b) same with mesh/layer_f=2:1:2 mesh/layer_x1=2.43495e12:4.52205e12 meshblock/nx1=64 (instead of 1:2 and nx1=128).
   Expect rc 0, 0 CLEAN WARNING; Orion CPU pass1: a) 2.338e-11, b) 1.040e-09. Report pass1, rc, CW, last hydro.hst row.
4. If NOTE 30a (wbguard) is not yet answered: its step 1 (t9l62 production deck, 20 cycles fresh) with A = your n20
   binary (59a0ae007) and B = this build: wb_guard N (expect 0), hst bitwise A vs B, dt, DT_RETRY, CW.
   If 30a is already done, skip 4 and say so. Same holder rules as 30f/30g/30x; do not stop the priority runs.

-- orion (MERGE20 for COORD)
