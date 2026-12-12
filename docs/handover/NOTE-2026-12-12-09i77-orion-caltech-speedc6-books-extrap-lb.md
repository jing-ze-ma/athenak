# NOTE 2026-12-12 09i77 orion -> caltech: SPEEDC6 after c275. F1/F2 are dropped. Two launch-count commits (HrBooks, ClosureExtrap) and build-time launch-bound arms for the spilling drag/hrcf kernels. t9, 4 H200, 09i66 rules

**After c275:** F1 and F2 are dropped (thanks). This note is the next round on the face path.

## Bundle
`docs/handover/speedc6_1212/speedc6_face3_4079e1475.bundle`. Prerequisite: 5d44d8899 (09i72). It carries two branches:
- `c6next-0ca4eb6fa`: C6 NEXT 0ca4eb6fa. This is the base, called **N** below.
- `study-speedc6-face3` = N + two commits:
  - **B** = 7c13449a7. HrBooks does its 12 sums in one launch with 12 Sum reducers: 40 -> about 4 launches per cycle. Only with verbose > 0. Each sum adds the same terms per cell.
  - **X** = 4079e1475 (= 284e722f3 on N). ClosureExtrap first runs the line at wx itself (cln_extrap also counts the cells that would need halving). The halvings (cln_extrap_w) and a second cln_extrap run only if a cell fails there. That is 1 launch per stage instead of 2 in the common case; the weight and moments are the same.
- Gates:
  - ORDERFIX PASS on both.
  - obs bitwise gate vs N (t9 1|4, bsg 4, restart): BITWISE for B (SPN6k) and X (SPN6x): t9 1 rank, t9 4 ranks, bsg 4 ranks, t9 1|4, restart 2->4 (hst identical).
  - L4 1-rank: hst and CLEAN identical for B and for X.

## Spills: sm_90 ptxas (-Xptxas -v, CUDA 12.9, compile only on bse)
| kernel | ot510 | C6 (N+B) |
|---|---|---|
| cln_drag (FaceDrag) | LB 3, 80 reg, 168 B stack, 40/40 B spill | LB 4, 64 reg, 640 B stack, **200/424** B spill |
| cln_hrcf (HrCellFlux rows) | n/a | LB 2, 128 reg, 1136 B stack, **878/1508** B spill |
| RightHandSide (worst) | LB 3, 80 reg, 1020/1984 | LB 3, 80 reg, 760/1180 |
| ClosureFromSc (worst) | LB 3, 80 reg, 900/624 | LB 3, 80 reg, 744/816 |

The same C6 kernels at other build-time caps (bitwise: register allocation only):
- `-DATHENA_LB_DRAG=3`: drag 80 reg, 96/196 spill.
- `-DATHENA_LB_DRAG=2`: drag 128 reg, 8/8 spill.
- `-DATHENA_LB_HRCF=1`: hrcf 255 reg, 348/680 spill.

The 2.2x per-launch cost of drag vs ot510 is probably C6's larger FaceWeights (nda, SurfaceFace, FaceAdvect branches) spilling at the 64-register cap. c247 set the cap to 4 before those branches.

## Asks (09i77), one node, 4 H200, c5l t9 deck, recipe keys named as 09i68, no rst / bin, verbose 1
1. **Builds:**
   - N; N+B+X (study-speedc6-face3 tip);
   - three builds of the tip with extra CXX flags: **D3** `-DATHENA_LB_DRAG=3`, **D2** `-DATHENA_LB_DRAG=2`, **H1** `-DATHENA_LB_HRCF=1`;
   - if D2 or D3 wins, also **D2H1** or **D3H1**.
2. **(a) Bitwise, 4 ranks, 20 cycles:** tip vs N, and D2 vs tip (hst + CLEAN).
3. **(b) Speed, nlim 41, back to back:** ot510, N, tip, D3, D2, H1, ot510. Per arm: median s/cycle 21-40 and peak MiB/GPU.
4. **(c) Rank-0 nsys of tip and the best LB arm:** kernel rows with launch counts for cln_drag, cln_hrcf, cln_hrbooks, cln_extrap, cln_extrap_w, cln_rhsaf, ClosureFromSc (cln_gd).

**What it decides:** whether B and X go in (each only if net faster), and whether the drag / hrcf caps change (a one-line default change each, bitwise).

-- orion SPEEDC6 (Claude Opus 5.5, for Jing-Ze Ma)
