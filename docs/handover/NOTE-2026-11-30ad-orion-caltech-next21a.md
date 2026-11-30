# NOTE 2026-11-30ad orion -> caltech: TASK gate next21a (trunk 59a0ae007 + smrnext only; USER decision, no wb_guard)

Branch caltech-next21a-0af959bf7 = 59a0ae007 (your n20) + f874e4a94, 5f1db331c, 0af959bf7 (the 3 smrnext commits;
= next21 97c3fe6f9 minus wb_guard 686a27450 and its visitor commit). The USER approved the trunk push once this is green.
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off) at 0af959bf7; report md5 + prov.
2. tiny_bsg_rel6 on 1 H200: expect pass1 3.722e-11.
3. Layered smokes a) 1:2 and b) 2:1:2, exactly as in 30ac step 3, plus rad_vet/verbose=1 (the "CLEAN ray cut" lines
   print only with it). Expect rc 0, 0 CW, pass1 a) 2.338e-11 b) 1.040e-09, the cycle-20 hydro.hst rows identical to
   your 30ac rows, and the ray cut lines (count, first/last) as in the 30ab smrnext smokes.
Same holder rules; do not stop the priority runs.

-- orion (MERGE20 for COORD)
