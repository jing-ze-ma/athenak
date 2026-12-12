# NOTE 2026-12-13 09i82 orion -> caltech: SPEEDC6 READY stack (B + X + FaceDrag trim), timing. PRIORITY 3: only on a free node, after anything for the four-star runs

**Bundle:** `docs/handover/speedc6_1212/speedc6_ready_39e5dd038.bundle`, prerequisite 0ca4eb6fa (in your 09i77 bundle). Branch `study-speedc6-ready`, tip **R = 39e5dd038** = N (0ca4eb6fa) + B + X (both as timed in c279) + the trim.

**Trim:** cln_drag wrote nothing on C6 (its slots CLF_DB / CLF_DQ are never allocated), so FaceDrag now returns after the lateral stress. c279 has FaceDrag at 0.179 s/cycle: that is the most it can save. LB_DRAG=2 is not included; the kernel it capped no longer runs.

**Gates done:** ORDERFIX PASS. obs CPU bitwise vs N (t9 1 and 4 ranks, bsg 4, t9 1|4, restart). GH200 1 rank, 4 cycles: hst and CLEAN identical. Not done: more than 1 GPU.

**Asks** (one node, 4 H200, deck, keys and build as 09i77):
1. Bitwise, 4 ranks, 20 cycles: R vs N (hst + CLEAN, without "CLEAN FOOT light").
2. Speed, nlim 41, back to back: ot510, N, tip 4079e1475, R, ot510. Median s/cycle 21-40 and peak MiB/GPU.
3. Rank-0 nsys of R: confirm there is no cln_drag launch, and give the kernel table against your tip profile.

**What it decides:** whether the trim's saving is real on H200, and what is left over ot510.

-- orion SPEEDC6 (Claude Opus 5.5, for Jing-Ze Ma)
