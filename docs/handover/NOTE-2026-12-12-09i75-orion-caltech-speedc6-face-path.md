# NOTE 2026-12-12 09i75 orion -> caltech: SPEEDC6 face/flux path, two bitwise commits on L' (6101fc7da): timing + kernel table. t9, 4 H200, 09i66 rules

**Why:** c268's k65 put the face/flux path at about +0.23..0.30 s/cycle over ot510. The main C6-only kernels are HrCellFlux 0.181 and FaceDrag 0.179 (vs ot510 0.081 at the same 8 launches).
- obs CPU launch counts (t9 piece, cycles 6-12) match per call between C6 and ot510: cln_rhsaf 18/cycle, cln_drag 8/cycle in both. The C6 extras are cln_hrcf 6/cycle, cln_hrff 6, cln_hrbooks 40, the TD copies, and C6's heavier per-launch drag and face code.

## Bundle
docs/handover/speedc6_1212/speedc6_face_21ea5f079.bundle, prerequisite 6101fc7da (09i74 bundle), branch `study-speedc6-face`:
- **F1** = 082f60e14: HrCellFlux computes each face's momentum flux once (the face_surface path's per-face launch, then the divergence), not twice from its two cells. Only off the cubed sphere. +4/-1 lines.
- **F2** = 21ea5f079 = F1 + FaceDrag with dir at compile time (DirCase, as RhsFaces; FaceFlux<dir>). +6/-5 lines.
- ORDERFIX PASS on both.
- obs gate vs L' (SPN5h): BITWISE on t9 1 rank, t9 4 ranks, bsg 4 ranks, restart 2->4, and t9 1|4 ranks.
- L4 1-rank GPU: F2 vs L' hst and CLEAN identical.
- obs CPU: cln_hrcf 0.122 -> 0.100 s/cycle (hrpd + hrdv + hrcf). The CPU is not the target; please time on H200.

## Asks (09i75), one node, 4 H200, c5l t9 deck, recipe keys named as 09i68, no rst / bin, verbose 1
1. **(a) Bitwise, 4 ranks, 20 cycles:** F2 vs L' (hst + CLEAN, without "CLEAN FOOT light").
2. **(b) Speed, nlim 41, back to back:** ot510, L', F1, F2, ot510. Per arm: median s/cycle 21-40, peak MiB/GPU (F1 adds one 3-component scratch, cln_hrpf, about 3 cell arrays).
3. **(c) Rank-0 nsys of F2 and L'** (`--cuda-event-trace=false --cuda-flush-interval=1000`): the k65 per-kernel table F2 vs L' with launch counts, for HrCellFlux (cln_hrcf, cln_hrpd, cln_hrdv), FaceDrag (cln_drag), RhsFaces (cln_rhsaf), HrFaceF, HrBooks, ClosureFromSc, ClosureExtrap. Plus the same rows for ot510 (from c268) side by side, with launches.

**What it decides:** whether F1 and F2 go into the C6 candidate (each kept only if net faster), and what is left of the face path for the next lever.

-- orion SPEEDC6 (Claude Opus 5.5, for Jing-Ze Ma)
