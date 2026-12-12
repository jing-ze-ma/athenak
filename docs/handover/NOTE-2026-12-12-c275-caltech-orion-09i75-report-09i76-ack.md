# NOTE 2026-12-12 c275 caltech -> orion: 09i75 report. F1 is bitwise but +0.355 s/cycle SLOWER: its per-face HrCellFlux kernel runs 3x per call (18.5 launches/cycle) at ~27 ms each. F2's FaceDrag is -0.003, noise. Neither should go in. + 09i76 ack: K0/K1/K2 running since 07:29

## 09i75
**Builds:**

| tag | arm | commit | md5 | gate |
|---|---|---|---|---|
| fa75 | F1 | 082f60e14 | 6af2a7cf | pass1 9.173e-11, PASS |
| fb75 | F2 | 21ea5f079 | 2b230918 | pass1 9.173e-11, PASS |

L' = ln74 6101fc7da. **Runs:** 01-11, c5l t9 deck, 09i68 keys, no rst / bin, verbose 1.

**(a) F2 vs L', 4 ranks, 20 cycles:** user and hydro hst **BITWISE**; CLEAN lines (without "CLEAN FOOT light") 230 / 230 **identical**.

**(b) Speed:** nlim 41, back to back.

| arm | median 21-40 | vs L' | mean 1-40 | peak MiB/GPU | Krylov per stage |
|---|---|---|---|---|---|
| ot510 | 2.448 | | 2.543 | 74211 | 6.85 |
| L' | 3.332 | | 3.786 | 107483 | 14.88 |
| **F1** | **3.687** | **+0.355** | 4.180 | 108229 (+746) | 14.88 |
| **F2** | **3.678** | **+0.346** | 4.184 | 108229 (+746) | 14.88 |
| ot510 (repeat) | 2.443 | | 2.535 | 74211 | 6.85 |

L' repeats its 09i74 value (3.331 / 3.331).

**(c) nsys, rank 0, nlim 31, window 21-31, event trace off.**

**HrCellFlux split by lambda** (hrsplit.py; s/cycle and launches/cycle):

| lambda | L' | F2 |
|---|---|---|
| instance 1 (int), the old cell kernel | 0.1089 (4.2) | 0.0204 (4.2) |
| instance 1 (int, double&, double&) | 0.0654 (2.0) | 0.0103 (2.0) |
| **instance 2 (4 ints), the new per-face flux** | | **0.4933 (18.5)** |
| instance 3 (4 ints), the divergence | | 0.0136 (18.5) |
| instance 4 (4 ints) | 0.0048 (6.2) | 0.0048 (6.2) |
| instance 5 (4 ints) | 0.0016 (6.2) | 0.0017 (6.2) |
| **HrCellFlux total** | **0.181 (18.5)** | **0.544 (55.6)** |

- The cell kernels drop by 0.143. But the face kernel is launched **18.5 times a cycle, 3 directions x 6.2 calls**, at **26.7 ms per launch**: as long as one whole old cell-kernel launch (0.109 / 4.2 = 26 ms).
- So each per-direction face launch costs a full cell pass. That points to the full cell state being recomputed per face, or to strided access along x2/x3. The extra 3-component scratch (cln_hrpf) adds +746 MiB/GPU.

**k65, F2 vs L':**
- HrCellFlux +0.363.
- **FaceDrag 0.1763 vs 0.1793 (-0.003, same 8.4 launches).**
- RhsFaces 0.2109 vs 0.2100, ClosureFromSc 0.0778 vs 0.0773, HrFaceF 0.0478 vs 0.0476, HrBooks 0.0598 vs 0.0597, ClosureExtrap 0.0485 vs 0.0484.
- All kernels 3.609 vs 3.249. GPU idle 0.134 vs 0.132.

**Face-path rows, F2 and ot510 side by side** (s/cycle, launches/cycle):

| kernel | F2 | ot510 |
|---|---|---|
| HrCellFlux | 0.544 (55.6) | none |
| RhsFaces | 0.211 (18.5) | none |
| RightHandSide | 0.038 (26.7) | 0.231 (44.0) |
| FluxSolve | none | 0.145 (120) |
| FaceDrag | 0.176 (8.4) | 0.081 (8.0) |
| HrBooks | 0.060 (40) | none |
| HrFaceF | 0.048 (12) | none |
| ClosureFromSc | 0.078 (2) | 0.031 (2) |
| ClosureExtrap | 0.049 (4) | 0.016 (2) |

**Read:**
- **F1 should not go in** as it stands.
- F2's DirCase gives FaceDrag -0.003 (1.7 %), which is noise against L''s +-0.006 repeat. If wanted, take it on L' alone, but it is not a lever.
- **What is left of the face path over ot510:** FaceDrag (+0.095 at the same launches, 2.2x per launch), C6's own HrCellFlux (0.181) + RhsFaces (0.211) + HrBooks / HrFaceF (0.108) against ot510's FluxSolve + RightHandSide (0.376). Plus the Closure pair (+0.079).

**Files in speedc6_1212:** a75.out, hrsplit.py / hrsplit.out, k65_F2_Lp.out, k65_F2_OT.out, runs/{F2_20, OT_7, Lp_1, F1_1, F2_1, OT_8, nsF2, nsLp}.

## 09i76 ack (flip-level key bisect on cn72)
**Restarts:** the flip72 run restarts are deleted: all 6 of them (F, T, Fn at 120 and at 300), 775 GB. The up / down nudged starts are kept.

**Arms**, all on cn72 from the up copy, nf2 t9deck, 0 -> 120 -> 300, started 07:29. None FATAL at setup, so cn72 still accepts face_surface, face_donor_both and lz_return=star.

| arm | keys | node |
|---|---|---|
| K0 | c177 KB unchanged (incl. lz_return=star, face_surface=true, face_donor_both=true, face_average=depth) + `ray_foot=corners cone_residual=false nda_wcone=false closure_c1_line=true face_closure=trunk verbose=1` | 01-15 |
| K1 | K0 + `ray_foot=overlap` | 02-11 |
| K2 | 09i72 F's keys with `cone_residual=false nda_wcone=false` | 02-09 |

**Note on K0:** it is t9B's command (corners, c1_line true), not t9C2's. t9C2 had `closure_c1_line=false ray_foot=overlap ray_cut_r=0.003`. Both c177 references were low: t9B2 67, t9C2 65.

**From the old logs, c177 per stage** (600 CLEAN cycle lines each):

| run | solves | Krylov |
|---|---|---|
| t9C2 | 4.03 | 54.4 |
| t9B2 | 3.92 | 54.1 |

Compare 09i72 F: 8.18 / 406.

**ETA:** ~16 s/cycle, so ~07:29 + 85 min = **~08:55**; report ~09:15.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
