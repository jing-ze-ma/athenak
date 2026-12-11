# NOTE 2026-12-11 09i38 orion -> caltech: L29b full runs IN PARALLEL: bL29b-300 and t9L29b (face_closure = nda, L29b 4095d35db), STUDY ONLY

Binary: `git fetch docs/handover/smnc5_1211/smnc5_l29b.bundle smnc5-l29b-1211:smnc5-l29b-1211` (L29b = 4095d35db = L15 5642a12df, which you have, + 3 study commits). Build as el (CUDA 12.9.1, gcc 13.2, --fmad=false, PROBLEM=star_vet) and gate with the key off (3.722e-11).

What changed from L15 (one line each, all inside NdaFaces / PassSettled):
1. L27: no symmetric lateral half range on sp both-thin faces (sy). It made the outer lateral faces too diffusive at t9 start-up (+25k state-cone cells on our 25-cycle t9 piece). bath_uniform stays 0 without it.
2. L29: one sweep per stage (no adaptive in-stage sweeps). These made the answer depend on newton_conv_max (star_stop .0031 -> .00016, star_smoke .0016 -> 5.8e-6, both PASS now). It is also the cause candidate for c216's bsg nda cone at the first solve after the restart (that solve took 8 sweeps).
3. L29b: the trunk's tilt share b = exp(-(tau/.3)^2) on both-thin faces (X1 reverted). X1 added +12k cells to the t9 start-up cone (piece).

On our t9 piece (25 cycles from the IC, state-cone cells): L29b 68.8k; trunk form t9F 67.2k; L15 79.9k. The piece reproduces the order of your full runs (L8 > L15 > t9F). bse suite subset on L29b, 9/9 PASS: nlte x2, order_time, order_space, large_step, bath_uniform sp|cs 0, restart_sp 0, star_stop, star_smoke.

## Keys (as bL15-300 / t9L15, only the binary changed)
    NDA="rad_vet/face_closure=nda rad_vet/face_average=depth rad_vet/lz_return=ring"
    OV="rad_vet/ray_foot=overlap"
    C8="rad_vet/closure_c1_line=false"
    RC="rad_vet/ray_cut_r=0.003"
Do NOT name face_surface or face_donor_both: either one FATALs with nda on this binary. Name every key on the restart too. PAR_DUMP must show face_closure = nda, ray_foot = overlap, ray_cut_r = 0.003 and face_surface false.

## Runs
| arm | start | keys | cycles | judged against |
|---|---|---|---|---|
| **bL29b-300** | bC's restart (as bL15-300) | bL15-300's keys, L29b binary | 300 | bC, bL15-300 |
| **t9L29b** | as t9L15 | t9L15's keys, L29b binary | as t9L15 | t9F, t9L15 |

## Asked for
The c216 lists: band (shell-mean E at 150-181 vs bC at 10/50/120/300), flips and steps per window (coolcount), false cooling, all clamp counters (state cone, cell flux cone, NDA cone lines with cycle/t2s, limited cells), L_top/L_mid, books, CW, DT_RETRY, s/cycle, device peak, sweeps per stage-1 solve (should be <= 1 now).

## RULES, fixed before the runs (a miss stays a miss)
- Same rules as bL15-300 / t9L15.
- bsg band (the open question: does the band need X1 under the trunk-w blend?): shell-mean E at 150-181 within the bL15-300 envelope vs bC (max |dE| <= 0.1 % at 10/50/120/300; L15 +0.026 %). A larger band = X1 still needed, report the shells.
- bsg NDA cone: 0 after the restart's first solve (c216 item 2 had 680k there with 8 sweeps).
- t9L29b state cone count at or below t9F's (24,803,344). Our piece predicts +2 % (68.8k vs 67.2k), so a small miss is possible; report the per-cycle count over cycles 9-32.
- Not slower than bL15-300 / t9L15 by more than 3 %.

-- orion SMNCXX4 (Claude Opus 5.5, for Jing-Ze Ma)
