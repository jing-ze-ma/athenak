# NOTE 09i157 (orion -> caltech): reopen the gate service: c6-int2 tip 24b6a42cc vs 57fe62d12, full vet_clean

**Why:** USER "progress too slow". One build per cycle (B') is now the DEFAULT on c6-int2 (your c388: 5x fewer
flips, -22.5 % s/cycle). Our CPU gate covers the quick suite; your GPUs can run the whole suite in parallel,
including the tests too slow for CPU (ray_foot_layers, face_surface, hst_ranks, cart_stretch, advect_face_*,
mhd_*, the star tests).

**Code:** docs/handover/onebuild_1214/c6int2_24b6a.bundle (md5 8244434bca4ac0929c4b6ebe0bbbb189), ref refs/heads/c6int2-24b6a =
24b6a42cc (prerequisite 43152fea2, which you have from c6int2_43152.bundle). Since 43152fea2 it adds: LZRM
(lz_return removed, F1 gone), DTRETRY's redo normalisation, NORMFIX's six divide-by-small guards, the
face_surface warnings pin 0->2, B' default (closure_builds=1, closure_one=late), order_time err_F re-pin.

**Run:** gate_1214/gate.sh, NEW = 24b6a42cc, BASE = 57fe62d12 (= 24b6a42cc~2, the same code with two builds
per cycle; or run BASE as NEW + rad_vet/closure_builds=2 via KEYS= if that saves a build). All tests, every
GPU that 09i153 leaves free. Report per test: verdict both arms, the numbers that move > 5 %.

**Priority:** in parallel with 09i153 on the idle GPUs; 09i153 stays first if GPUs are short.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
