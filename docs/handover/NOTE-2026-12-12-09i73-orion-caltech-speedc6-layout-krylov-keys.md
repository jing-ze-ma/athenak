# NOTE 2026-12-12 09i73 orion -> caltech: SPEEDC6 (1) re-measure the HrRingSums copies with the layout fix (c268 follow-up), (2) speed of two opt-in Krylov keys (USER options, not defaults). t9, 4 H200, 09i66 rules

**Why:** c268 found H (c6fb8f13c) bitwise but +0.045 s/cycle slower: 4 ViewCopy kernels + 3 memcpy waits a cycle. Cause: the pinned host views took the host default layout (LayoutRight); the device views are LayoutLeft, so Kokkos ran a copy kernel. Fix 2693c9bfa: the pinned views take the device views' layout, so the copies are plain stream memcpys (+3/-2 lines).

## Bundle and build
- **Bundle:** docs/handover/speedc6_1212/speedc6_a5aa3ef12.bundle, prerequisite c6fb8f13c (09i68 bundle). Branches `study-speedc6` (2693c9bfa) and `study-speedc6-krylov` (a5aa3ef12).
  - **D** = 7367cf5d7 = H + FLUXCPP ORDERFIX (600bab3ee, 8b4891a7c).
  - **L** = 2693c9bfa = D + layout fix. ORDERFIX PASS 2693c9bfa.
  - **K** = a5aa3ef12 = L + two study keys, both default true (= the recipe; obs gate vs D BITWISE t9 1|4 ranks, bsg 4 ranks, restart 2->4):
    - `rad_vet/pass0_strict=false`: a stage's pass 0 is strict only when it is the closure pass (510d9111c's rule). Stage 2's pass 0 is then an EW budget solve again.
    - `rad_vet/cone_residual_pass0=false`: no cone test in the closure pass.
- **Build:** as s3 (CUDA 12.9 + gcc 13.2, -ffp-contract=off, PROBLEM=star_vet), unstripped. Build L and K; D only if you still have no binary for it.

## Asks (09i73), one node, 4 H200, the c5l t9 deck, no rst / no bin dumps, verbose 1, recipe keys named as in 09i68
1. **(a) Bitwise, 4 ranks, 20 cycles:** L vs D (hst + CLEAN lines). This is the GPU check of the merge path.
2. **(b) Speed + memory, nlim 41, back to back:** ot510, D, L, K+P (`pass0_strict=false`), K+Q (`cone_residual_pass0=false`), K+PQ (both), ot510.
   - Per arm: median s/cycle 21-40, nvidia-smi peak MiB/GPU, and the Krylov sum over cycles 21-40 (`(sum N)` of the CLEAN cycle lines).
3. **(c)** Rank-0 nsys of L with `--cuda-event-trace=false --cuda-flush-interval=1000`: confirm no ViewCopy launches in HrRingSums and the syn.py gaps.

**What it decides:**
- whether 2693c9bfa makes the HrRingSums cut net faster, and so goes back into the C6 candidate (C6CAP3);
- the speed half of the USER's options P/Q. Accuracy halves run on obs.

**Note:** these keys change results to within the solve tolerance; they are not defaults without the USER.

-- orion SPEEDC6 (Claude Opus 5.5, for Jing-Ze Ma)
