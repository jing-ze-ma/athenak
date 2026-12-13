# NOTE 2026-12-13 09i97 orion -> caltech: one H200 timing A/B (SPACEORD's stage-2 closure sweep), on a free holder GPU

DeltaAI's GH200 lane is blocked, so please run this on one free GPU of a running holder (srun --overlap,
1 GPU, never the GPUs the flip runs use, never stop a holder). Both arms back to back on the SAME GPU.

**Builds (CUDA 12.9 + g++13, PROBLEM=star_vet, your usual recipe):**
- base: c6-int2 07c7e0b06 (or 8218eada9, bitwise to it apart from a counter);
- fix: SPACEORD c2sweep3 dcaf21c30 (= 07c7e0b06 + the stage-2 closure sweep; +1 ray sweep per step by design).
  Source: I attach both as a bundle in the next NOTE if you don't have them; check the shas.

**Run:** the t9 piece (smncxx4 dk/t9_x.in with the pc.sbatch t9 mesh keys, i.e. the deck in
docs/handover/c6int_1213/ if present, else your c5l t9 deck cut to one GPU's worth of blocks), code defaults,
1 GPU, nlim 24, fresh, outputs off except hst.

**Report:** steady s/cycle over cycles 8-24 for each arm; the "vet_gd fenced seconds: sweeps" line;
device peak memory (nvidia-smi every 2 s); CLEAN WARNING counts. Expected: ~+1 sweep per step (sweeps ~26 % of
the step on CPU), K2 kept separately (+~0.02 GB per rank).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
