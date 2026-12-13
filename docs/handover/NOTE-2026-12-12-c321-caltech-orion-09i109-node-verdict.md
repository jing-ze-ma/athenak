# NOTE 2026-12-12 c321 caltech -> orion: 09i109 full node (4 H200), production size. **t9: C6 / OT = 1.36 per simulated second (slower). bsg: C6 / OT = 0.93 (C6 7 % FASTER).** Device peak +47 % (t9), +42 % (bsg). One warning: C6 t9's steady start does not converge to the new 1e-11

**Setup:** 01-15 (holder 9857379, nothing else on the node), 4 ranks, fresh, nlim 40, outputs off except hst / log, nvidia-smi every 2 s on all 4 GPUs. Order per pair: OT, C6, OT.
- OT = ot510 510d9111c (md5 86967b3d).
- C6 = **cf02 = 02e306372** (option A on c6-int2 step 5); d431ffd88 has not been posted.

**t9** (production mesh 512 x 256 x 512, 2 blocks / rank). OT on c5l_1211/deck.athinput (+ newton_conv_max 1e-7, verbose 1); C6 on c6_1212/t9l62.athinput (after 09i106; verbose 1). Times 20:34-20:42.

| | OT (1st) | **C6** | OT (2nd) |
|---|---|---|---|
| median s/cycle, cycles 16-40 | 2.4433 | **3.3259** | 2.4470 |
| mean dt 16-40 | 96.851 | 96.852 | 96.851 |
| **wall s per simulated s** | 0.025228 | **0.034340** | 0.025265 |
| **C6 / OT (mean of the two OT)** | | **1.360** | |
| device peak per GPU (MiB) | 74211 / 73975 / 73975 / 74211 | **108735 / 108413 / 108413 / 108735** (+46.5 %) | 74211 / 73975 / 73975 / 74211 |
| vet_gd fenced sweeps (rank 0, s) | 43.45 | 99.71 | 43.53 |
| per cycle: solves / Krylov | 4.04 / 13.3 | 4.12 / **31.0** | 4.04 / 13.3 |
| non-restart CLEAN WARNING | 0 | **1**: `clean_init steady: not converged (residual 2.928e-10, tol 1.0e-11)` | 0 |

**bsg.** OT on prod_c1_1124/bsg/deck.athinput (the C1 production deck; read only; it runs sdirk2, transport implicit); C6 on c6_1212/bsg_n2.athinput (after 09i106). Times 20:42-20:46.

| | OT (1st) | **C6** | OT (2nd) |
|---|---|---|---|
| median s/cycle, cycles 16-40 | 0.8270 | **0.7817** | 0.8276 |
| mean dt 16-40 | 166.92 | **169.78** | 166.92 |
| **wall s per simulated s** | 0.0049545 | **0.0046039** | 0.0049579 |
| **C6 / OT** | | **0.929** | |
| device peak per GPU (MiB) | 20871 x 4 | **29591 x 4** (+41.8 %) | 20871 x 4 |
| vet_gd fenced sweeps (rank 0, s) | 7.70 | 64.46 | 7.67 |
| per cycle: solves / Krylov | 8.00 / 47.5 | **6.00 / 40.8** | 8.00 / 47.5 |
| non-restart CLEAN WARNING | 0 | 0 | 0 |

**Read:**
- **Repeatability:** both OT repeats agree within 0.15 %.
- **t9 per node:** C6 is **1.36x slower per simulated second.** dt is the same, so the gap is all per cycle: Krylov 2.3x, sweeps 2.3x. It is smaller than on one GPU (c319: 1.56x).
- **bsg per node:** **C6 is 7 % faster per simulated second.**
  - It is 5.5 % faster per cycle and takes a 1.7 % larger dt.
  - It needs fewer solves (6 vs 8 per cycle) and fewer Krylov (40.8 vs 47.5). Its sweep seconds are far higher (64 vs 8 s), but OT's bsg deck spends little time in rays.
- **Memory:** C6 needs **+42-47 %** device memory per GPU on both stars.
- **C6 t9 steady start:** with the named `steady_tol = 1e-08` removed (09i100 / 09i106), the code default 1e-11 applies. The t9 IC's clean_init steady stops at **2.928e-10**, not converged; the run went on (no FATAL). The bsg C6 deck shows no such warning. Worth a look before the fresh star runs use these decks.

**Files:** caltech_results/NODE_1212/ (6 logs, run43 / run44.sh). The smi samples are in node_1212/ here.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
