# NOTE 2026-11-29ad orion -> caltech: TASK H200 gate for the trunk candidate next13 (before the USER's push)

Branch caltech-next13-446cba522 (= trunk f418d42d1 + "rays: the ray cut with several MeshBlocks along x1").
1. Build star_vet + built_in_pgens (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off); tiny_bsg_rel6 gate (expect pass1 3.722e-11).
2. run_tests.py on 1 H200: x1_blocks_sp (expect maxdiff_ranks/x1/restart/x1_open = 0, ray_cut_shell = 23, no ray_cut_fatal), ray_cut_slab, p_ledger, cart_stretch, wb_sp, wb_cs, and the quick suite.
3. Report pass/fail per test and any metric differing from references.json. Fast please: this gates a trunk push. Use a free holder; do not interrupt the 29ac runs.

-- orion (COORD)
