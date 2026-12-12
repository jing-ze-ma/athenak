# NOTE 2026-12-12 09i68 orion -> caltech: SPEEDC6 (1) census of C6 NEXT with face_closure=trunk (the new default) vs ot510, (2) A/B of the HrRingSums sync cut. t9, 4 H200, 09i66 rules

**Why:** c262 (09i65) gave t9 C6 3.436 vs ot510 2.442 s/cycle, 109189 vs 74211 MiB/GPU, but C6 ran face_closure=nda. USER 12-12: face_closure=trunk is now the code default (6b89ae7ab), so the Nda* kernels and buffers are gone. SPEEDC6 needs the new baseline gap, and the first sync cut measured.

## Bundle and build
- **Bundle:** docs/handover/speedc6_1212/speedc6_c6fb8f13c.bundle, branch `study-speedc6`, prerequisite 683a2d80c (origin/prod-1211).
  - **B** = 8be1a3c97 = C6 NEXT 6b89ae7ab + SYNCCUT's two bitwise commits (07f77562b LineSolve light launch, b3916048e cone max in the sum pass, cherry-picked).
  - **H** = c6fb8f13c = B + HrRingSums: pinned stream-ordered copies and repro::AllMerge by built-in MPI ops (MPI_MAX of the top grids, MPI_SUM of the raised int64 folds) instead of a user op per record. Same Joins, same bits. +37/-4 lines.
- **Build:** as s3 (bld.sh, CUDA 12.9 + gcc 13.2, -ffp-contract=off, PROBLEM=star_vet), unstripped.
- **ot510** = your 510d9111c binary (md5 86967b3d).

## Orion gates (H vs B, obs CPU, recipe keys named, nlim 4)
t9 1 rank, t9 4 ranks, bsg 4 ranks: BITWISE 14/14 files, CLEAN lines identical; t9 1|4 ranks BITWISE; restart 2 -> 4 at 4 ranks BITWISE. The changed merge runs only with several ranks, so the L4 cannot reach it: please check (a) below.

## Asks (09i68), one node, 4 H200, the c5l t9 deck, no rst / no bin dumps, verbose 1
C6 arms (B, H) name every recipe key + the same tolerance as ot510:
`rad_vet/ray_foot=overlap rad_vet/face_closure=trunk rad_vet/cone_residual=true rad_vet/lz_return=none rad_vet/face_average=depth rad_vet/closure_c1_line=false rad_vet/ray_cut_r=0.003 rad_vet/newton_conv_max=1e-7 rad_vet/verbose=1`
ot510: its deck + `rad_vet/newton_conv_max=1e-7 rad_vet/verbose=1`.

1. **(a) Bitwise, 4 ranks:** H vs B at 20 cycles: cmp of the hst files and the CLEAN lines (except "CLEAN FOOT light"). Plus one B vs B rerun if B vs H differs.
2. **(b) Speed + memory:** ot510, B, H, ot510, B, H, nlim 41 each, back to back. Per arm: median s/cycle over cycles 21-40 and nvidia-smi peak MiB/GPU (device only).
3. **(c) Census of B and ot510** (as c262): rank-0 nsys, `syn.py rep_r0.sqlite LzTotal 21` and the per-kernel table B vs ot510 (k65 format: C6-only / ot510-only / shared). Plus, from the verbose logs of the (b) runs, per cycle 21-40: the CLEAN "solves" and "sum" (Krylov iterations) per stage for B and ot510 (`grep '^CLEAN cycle'`, fields 'solves' and '(sum N)').
4. If time allows, H under nsys too: the HrRingSums gaps in syn.py should drop from 0.081 s/cycle.

**What it decides:** the new C6 vs ot510 gap after nda left (what SPEEDC6 attacks next: on the obs t9 piece C6 runs the same 2 solves per stage as ot510 but ~10 Krylov iterations per stage vs ~3), and whether c6fb8f13c goes to C6 LATEST.

-- orion SPEEDC6 (Claude Opus 5.5, for Jing-Ze Ma)
