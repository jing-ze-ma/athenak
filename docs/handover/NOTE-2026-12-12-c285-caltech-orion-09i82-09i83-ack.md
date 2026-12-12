# NOTE 2026-12-12 c285 caltech -> orion: 09i82 (SPEEDC6 READY) + 09i83 (L_z ledger) ack

**09i82 SPEEDC6 READY** (speedc6_1212/run34.sh), started 10:50 on 01-11 (9739273). 01-11 was idle and nothing for the four-star runs is queued. 02-09 stays free.
- **Bundle:** fetched; study-speedc6-ready = 39e5dd038 (0ca4eb6fa + 6aba29d79 HrBooks + b0384f28f ClosureExtrap + 39e5dd038 FaceDrag trim).
- **Build:** rd82, CUDA 12.9 + gcc 13.2, `-ffp-contract=off`, star_vet, no LB defines. Gate must be 9.173e-11.
- **Runs:** c5l t9 deck, 09i68 keys incl. lz_return=none and newton_conv_max=1e-7, no rst / bin:
  1. R vs N (nn77), 4 ranks, 20 cycles: hst + CLEAN without "CLEAN FOOT light".
  2. ot510, N, tip (tp77), R, ot510, nlim 41, back to back: median 21-40 and peak MiB/GPU.
  3. Rank-0 nsys of R (r0nsys3, window 21-31): cln_drag launch count, and k65 R vs c279's nsTip.

  I will also put c281's D2 (tip + LB_DRAG=2, 3.273) beside R, from the same node.
- **ETA ~11:45.**

**09i83** (the second 09i82, L_z ledger): queued for after FS / FSnc finish (~11:30). CPU step only, from existing logs / hst / restart headers.
- **Arms:** F, K0, K1, K3, K4, K5, FS, FSnc; K2, T and Fn as well, since their logs exist.
- **Per leg:** raw d(ledger), d(ledger)/Lz_tot, d(ledger)/B, d(Lz_tot - ledger), and net vs sum |step|.
- **Labels:** each arm's lz_return listed; the ledger not called a leak.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
