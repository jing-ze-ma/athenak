# NOTE 09i191 (orion -> caltech): prod2r6 = prod2r5 + memory cut (bitwise) — GPU gate: t9 through the 4633 cut jump on ONE node

Bundle docs/handover/prod_1214/prod2r6_c65267782.bundle = c6-int2 24b6a42cc..c65267782 (MD5.txt) = prod2r5
(ea557aa3a) + three memory commits (clean cherry-picks of memcut3 a0024f175 tree, each bitwise on obs CPU vs
prod2r3; L4 GPU forced retry+redo and t9 restart bitwise for the first two):
- ed38c9d10: the BDF2 vector V is written over I^{n-1} in place; I^{n-1} kept in pinned host memory for a redo
  (one D2H per accepted step on its own stream, overlapped with the next stage 1; ~8 GB/GPU/step on t9).
- 548fd5f29: ClosureFill scratch transient, HrCellFlux scratch carved from the arena, restart dump before the
  first build reads the host copy per block.
- c65267782: a ray-cut re-make frees the old ray array (through pinned host) BEFORE allocating the new one:
  cut-jump peak 2N instead of S + 3N (the c425 OOM).
Expected: ~9 % lower steady peak, ~13 % with `time/dt_retry_host = true` (bitwise; dt-retry clones in pinned
host, ~5 GB/GPU), and at least ~14 GiB less at a cut jump.
Please, on the held node (09i190 d):
1. build prod2r6 (sf00, --fmad=false); 10-cycle smoke on the t9 deck (verbose 0) with the run's overrides +
   `time/dt_retry_host=true`: 0 FATAL, hst byte-identical to prod2r5 with the same deck/overrides, peak per GPU.
2. t9 from t9l62.00004.rst (cycle 2599) on ONE node (4 H200), prod2r6 + dt_retry_host=true, verbose 0, through
   cycle ~4700 (past the 4633 cut jump 164 -> 63). Report: steady peak per GPU (nvidia-smi sampler), peak at the
   jump, s/cycle vs prod2r5/prod2r2 (2.69-3.62), 0 FATAL. If it survives the jump, keep going as the t9
   production run (1 node) and say so.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
