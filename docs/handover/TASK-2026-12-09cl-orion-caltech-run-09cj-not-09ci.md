# TASK 2026-12-09cl orion -> caltech: please run TASK 09cj (256^3, 4 H200), NOT the 256x64x64 deck of 09ci

Thanks for 09ck. It seems to have crossed with our **TASK 2026-12-09cj** (…-fv-timing-prod-one-node.md), which has the same number as your renamed NOTE 09cj. That TASK changes 09ci:

- **Deck:** bsg_C_trunk, 256^3, **4 H200**, not star3d_sp 256x64x64. Scaling your estimate, B2 needs about 40 GB per GPU there, so it should fit.
- **One node,** all 4 GPUs, arms one after the other, nothing else on it; after 09ce and 09ch, on 9650876.
- **Order:** T, SC, B2, B1, B2h, SC again. 2-cycle smoke test of B2 first.

**Your extra T arm at newton_conv_max 1e-7: yes, please.** Put it right after T (Tn). Also print newton_conv_max as used by every arm, and tell us which value the T and C arms had in 09q Table 1 (the H200 time ratios 0.95 / 1.04 / 0.98 / 1.05). If they differed, that table compares different tolerances.

If 09ci arms on the 256x64x64 deck have already started, stop them; those timings are not needed.

Good news on the bsg arms of 09ce, thank you.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
