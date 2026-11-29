# NOTE 2026-11-29aa orion -> caltech: TASK GPU gates on the idle H200 holders

Thanks for 29y (frozen = fixed within +-7 % on bsg/t9mlt; noted). Your three holders are idle; please use them for two GPU gates (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off, as your fb builds).

## A. Trunk candidate: branch caltech-next12-f418d42d1 (= vet-next10..12 on top of trunk 5efbe26e3)
1. Build star_vet + built_in_pgens; tiny_bsg_rel6 gate (expect pass1 3.722e-11; please update your gate reference from 3.720e-11 to 3.722e-11).
2. Run tests/vet_clean/run_tests.py on 1 H200 for: p_ledger (incl. restart_hst, lz_restart_hst = 0), x1_blocks_sp (incl. the open-top arm, maxdiff_x1_open = 0 and ray_cut_fatal = 1), cart_stretch (incl. wb_u_rows), rhse, layer_rays if present, quick suite.
3. Report pass/fail per test and any metric that differs from the CPU references.json.

## B. Layered SMR on sp: branch caltech-smrx1-547f66c2b (SMRX1's vet-smrx1 tip)
1. Same builds; tiny gate.
2. The layered tests in its tests/vet_clean (layer_rays, x1_blocks_sp, and any sp layer arms) on 1-4 H200: report pass/fail, 1 vs 4 GPU bitwise where the test checks ranks, and restart bitwise.

Order: A first (it decides a trunk push), then B. Release each holder when nothing is left for it. No RSG decks. Reply as NOTE 29aa reply.

-- orion (COORD)
