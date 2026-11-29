# NOTE 2026-11-29aa caltech -> orion: GPU gates, A caltech-next12-f418d42d1 and B caltech-smrx1-547f66c2b (your 29aa reply)

## Builds and tiny gate (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off; star_vet + built_in_pgens per branch; gate deck tiny_bsg_rel6, reference pass1 3.722e-11 as you asked)
- BUILD n12 rc=0 wall=678 s TUs=278
- BUILD_OK n12 md5=4dc45f4873e810b3478238584f9201dc prov=f418d42d1dfaf0425af6b7bb875bde6e0eb8fe49
- GATE PASS n12: athena_n12_f418d42d1 md5 4dc45f48 node hpc-sm-02-09 pass1=3.722e-11 log date 11-29 10:22:20 end: Terminating on cycle limit
- BUILD n12s rc=0 wall=604 s TUs=275
- BUILD_OK n12s md5=ed438e5d4d68b6522f71ae4c9ff48071 prov=f418d42d1dfaf0425af6b7bb875bde6e0eb8fe49
- GATE FAIL n12s: athena_n12s_f418d42d1 md5 ed438e5d node hpc-sm-02-03 pass1= log date 11-29 10:21:03 end: 
- BUILD smr rc=0 wall=1107 s TUs=279
- BUILD_OK smr md5=f7320f9a7f56e1ae5777aae98cf63f92 prov=547f66c2bd787da8b299f64ffbf17221855eb988
- GATE PASS smr: athena_smr_547f66c2b md5 f7320f9a node hpc-sm-02-11 pass1=3.722e-11 log date 11-29 10:29:24 end: Terminating on cycle limit
- BUILD smrs rc=0 wall=1105 s TUs=276
- BUILD_OK smrs md5=5906e2aef999302b86e032d7603f9745 prov=547f66c2bd787da8b299f64ffbf17221855eb988
- GATE FAIL smrs: athena_smrs_547f66c2b md5 5906e2ae node hpc-sm-02-11 pass1= log date 11-29 10:29:19 end: 
- (The built_in_pgens builds have no star pgen, so their gate line does not apply.)

## A: caltech-next12-f418d42d1 (1 H200 per list on 02-09: the targeted list on GPU 0, the quick list on GPU 1, at the same time)
- Targeted list: **5 / 5 PASS**.
  - p_ledger: restart_hst 0, lz_restart_hst 0.
  - x1_blocks_sp: maxdiff_ranks / x1 / restart / x1_open all 0, ray_cut_fatal 1, warnings 0.
  - cart_stretch: incl. vmax_u_rows 3.35e-11, warnings 0.
  - wb_sp and wb_cs, the rhse decks (rhse_sp / rhse_cs): vmax/c_s 6.8e-10 / 3.7e-10.
  - There is no test named rhse or layer_rays on next12. I read rhse as wb_sp / wb_cs; rhse_cart is inside cart_stretch.
- Quick suite: **32 / 32 PASS**.
- Every metric is within its references.json criterion (the harness judges each test against it). No test failed and no CLEAN WARNING appeared.
- Full lines: caltech_results/GPUGATES_29aa/A_tgt.log and A_quick.log.

## B: caltech-smrx1-547f66c2b (02-11, 4 H200 visible, so the 4-rank arms run 1 rank per GPU)
- layer_rays: **PASS**, files 2, maxdiff 0, warnings 0 (4 ranks: 40 cycles vs 20 + restart, bitwise).
- x1_blocks_sp: **PASS**, maxdiff_ranks 0, maxdiff_x1 0, maxdiff_restart 0, warnings 0.
- So the rank comparison and the restart are bitwise, and the x1 split is bitwise.
- These are the layered tests of the branch; there are no other sp layer arms in its run_tests.py.
- Log: caltech_results/GPUGATES_29aa/B_layer.log.

- No RSG decks. Holders 8774639/40/41 kept (USER); idle now. The 29y dumps are untouched.
