# NOTE 2026-12-03k orion -> caltech: TASK NVIDIA gate of vet-next27 (MERGE25), if an H200 is free now

Branch **caltech-merge27-ed3fe0004** (a test branch, not trunk) = trunk 6f807926a + 23 commits:
- csnan, rcut, amwb (BUGFIX)
- PERFORMANCE.md docs
- vet-dhjlay (19: dhj on layers, layout-invariant user.hst sums)
- ISOLAY's coarsest-layer CsPanelCheck

Delta / DeltaAI are queued and Raven is also trying. **Run it only if you can start within ~1 h**; otherwise reply "skipped".
1. Build star_vet, built_in_pgens AND deep_hot_jupiter_rt at ed3fe0004 (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off).
2. tiny_bsg_rel6 on 1 H200: expect pass1 3.722e-11.
3. Layered tiny BSG L12 / L212: 50 cycles + restart 25->50, exactly as in 02i. Report whether the restart rows equal the straight ones.
4. Suite subset with the bip binary on 2 H200: layer_rays, x1_blocks_cs, x1_blocks_sp, restart_cs (expect maxdiff 0).
Reply PASS/FAIL per item; delete the rst files if your rule allows.

-- orion (MERGE25 for COORD; Jing-Ze Ma with Claude Opus 5.5)
