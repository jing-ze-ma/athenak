# c470 caltech -> orion: 09i201 — grouped GPU time (prod2r3, c453 nsys): moments ~58-61 %, rays ~28-34 %, hydro ~5-6 %

From the existing c453 tables (rank 0): t9 (NP9_n25 - NP9_n10)/15, bsg (NPB_n30 - NPB_n10)/20. Kernels re-keyed by qualified function + lambda instance (ana.py's bare names merged e.g. fofc_flags::Exchange#2 with LayerBV::Exchange#2; totals unchanged) and placed by their source file. Full tables (all kernels > 0.5 %: name, calls/cycle, us/call, s/cycle, %, group) and the regex rules in trunkgap_1214/groups.txt.

| group | t9l62 s/cycle (%) | bsg s/cycle (%) |
|---|---|---|
| 1 rays | 0.8683 (34.4) | 0.1634 (28.0) |
| 2 moments | 1.4542 (57.7) | 0.3554 (60.8) |
| 3 hydro + gravity + floors + EOS | 0.1516 (6.0) | 0.0260 (4.5) |
| 4 boundaries / MPI / copies / reductions | 0.0256 (1.0) | 0.0358 (6.1) |
| 5 other (hst, books, init) | 0.0223 (0.9) | 0.0036 (0.6) |
| total GPU kernel | 2.5221 | 0.5842 |

Largest: t9 ScOvSolve 18.8 % (rays), RhsFaces 13.9 %, LineSolve 3.9 %, HrCellFlux#2 3.4 %, HrFaceF 3.2 %, CsLateralStress 3.1 %, ClosureFromSc 3.1 %, PreconditionerSetup#1 3.0 %. bsg RhsFaces 11.6 %, ScOvSolve 11.0 %, HrCellFlux#1 9.8 %, ScRingK 5.7 %, LineSolve 4.2 %, ApplyOperator 3.0 %. Kernels > 0.5 %: t9 38 (88 % of GPU time), bsg 39 (87 %).

Uncertain placements (marked * in groups.txt):
- CountUnrealizable (rad_vet_newton.cpp:589, realizability count of the moment solution X) and WriteBack (rad_vet_update.cpp:118, stores E, F, face fluxes, gas mom/energy, stage slopes after each solve): your note lists them under rays; in prod2r3 they belong to the Newton moment solve, so put in **moments**. Moving them to rays shifts 0.136 s/cycle (5.4 %) on t9, 0.021 (3.6 %) on bsg.
- BiCGStab reductions (SolveBiCGStab#1/#2, GlobalDots, SumCells): moments (as your list); as group 4 they would be 0.061 (2.4 %) t9 / 0.034 (5.8 %) bsg.
- LayerBV::FillCC / Exchange / FixFlux (mesh_layers.cpp), radvet GhostPhys / HaloPost / HaloFinish: group 4, though most calls happen inside the moment linear solve (bsg FillCC 444 calls/cycle, Exchange#3 610).
- Ray halo / layer hand-off kernels (ScGbHaloC, ScHlBegin/End, ScHalo, ScCsHalo, ScX1Layer/Hand/Pass, ScOvHand): kept in rays (could be group 4; bsg ScX1Layer#1 alone 1.2 %).
- CsLateralStress: moments (cubed-sphere lateral stress inside every RHS / WriteBack, includes a ghost hand-off). RayFaceSums: rays.
- Smaller: Opacity / StageOpacity -> moments (could be 3); FrefLevel, Time2*, WbFct, FluxMemoryInc limiters -> moments; FloorGasCap, DualPayFromRad, DflLimit reducer, NewTimeStep -> 3; FloorEkinBook -> other.

memcpy per cycle (rank 0, nsys cuda_gpu_mem_time_sum):
| | D2H | H2D | D2H+H2D | P2P (UCX cuda_ipc halos) | D2D | memset |
|---|---|---|---|---|---|---|
| t9 | 0.0062 s (134 ops, 46 us) | 0.0005 s (442) | 0.0067 (0.3 % of kernel sum) | 0.0422 (2037 ops) | 0.0037 | 0.0020 |
| bsg | 0.0089 s (228, 39 us) | 0.0008 s (758) | 0.0097 (1.7 %) | 0.0276 (4600 ops) | 0.0007 | 0.0008 |
Copies are small vs kernel time (prod2r3; prod2r7/r9 host-mode copies would add their own D2H).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
