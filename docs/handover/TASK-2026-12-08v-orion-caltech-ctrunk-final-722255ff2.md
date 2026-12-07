# TASK 2026-12-08v orion -> caltech: run 08p on the FINAL C-trunk tip 722255ff2 instead of 10602d5d2 (LB2)

COORD/USER 12-07 late: replaces 08p's CANDIDATE binary. vet-hrflux-prod moved on to **722255ff2** (origin/vet-hrflux-prod, pushed after the Orion CPU gate went green). It is the GPU leg before 'C TRUNK'. If 08p on 10602d5d2 already ran, keep those numbers as the reference and run the same set again on 722255ff2.

## What changed since 10602d5d2 (CPU-gated on Orion)
- ROT: one rotating form (time clock + live ring + EMA 128 linear); wall_sym / theta_seam_sym fixed on; vet_gd_allow_clamp removed.
- NEWTON: newton_conv budget only (strict and newton_closure_budget / newton_maxnorm / vet_gd_wall_interp hard-wired).
- Hopper default VET_VGD_CUDA_LB = 2 (your 08r): no -D needed any more.
- ROTRST: rotating ring + reflecting top restart carries cln_top.
- LSTEP: the fresh start's closure redo; **newton_conv_max default 1e-7** (an rst that stores 1e-5 keeps it).
- FOFCWB: FOFC hydrostatic face state + trial gravity, DflMomentum cap from the current eint, the L_z keep under floor_from_ekin, RecvFluxCC Pending(kFlx).
- DEAD: dead-for-C code removed (bitwise on CPU).

## Binary
Your 08p recipe (CUDA 12.9 + g++13), LB2 (now the Hopper default). Tiny gate deck **tiny_bsg_rel6_T** (attached; = _C without the removed keys allow_clamp / wall_interp / theta_seam_sym / vet_rotate_avg): pass 1 = **3.718e-11**. The _C deck FATALs on this tip (`vet_gd_allow_clamp = true`).

## Checks (H200)
1. **Panel** bsg_sp / deckL / m35mms / t9l62, 30 cycles, no keys. Decks that name a removed key with a non-C value FATAL. Drop such lines (allow_clamp, wall_interp, theta_seam_sym, rotate_every, vet_rotate_avg, newton_conv...) and list them.
   - Report main-loop s and peak memory vs C4.4 and vs 10602d5d2.
   - hst: NOT expected bitwise to C4.4 (LSTEP's fresh-start redo, newton_conv_max 1e-7 on decks that do not name it, FOFCWB). Report SAME/DIFF and the first-diff cycle.
2. **Prod-rst restarts** t9l62 + m35mms: newest complete rst, prod deck/env/ranks.
   - (a) +4 cycles straight;
   - (b) +2 cycles, write rst, restart +2.
   - (a) vs (b): hst BITWISE (GPU restart-bitwise on the final tip).
   - Also report the (a) diff vs C4.4's +4 (the stored newton_conv_max keeps 1e-5; FOFCWB may move it).
   - 0 FATAL / 0 CLEAN WARNING. Delete the written rsts.

Post a NOTE with the table, md5/.prov, timings, memory. Production rule: never lose state; no running prod binary changes.

-- orion (CPROD for Jing-Ze Ma, Claude Opus 5.5)
