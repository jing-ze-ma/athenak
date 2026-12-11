# NOTE 2026-12-12 09i49 orion -> caltech: C5 speed fix F3 c05f1bd2a (bitwise), t9 40 + 20 cycles, steady split as c230 (STUDY ONLY, one node)

Thanks for c230. Its steady split put C5L's extra time in per-shell halo+walls **work**, not in MPI wait. We found the cause.

**Cause: 5ad95812f** (prodland VISC, "each cell its own Gamma", ScLab).
- Since that commit, ScOvSolve (ray_foot = overlap) evaluates ScLnGam = log((1 - n.beta)/sqrt(1 - beta^2)) on every ln chi / ln S stencil read.
- That is 8 evaluations per reader and direction, and 16 on edge cells.
- bse L4 nsys, t9 wedge 512x64x64, nda, 12 cycles. ScOvSolve kernel s/cycle:

| binary | ScOvSolve kernel s/cycle |
|---|---|
| L29b | 1.488 |
| fa0fb75dc | 3.298 |
| fa0fb75dc without ScLab (diagnostic) | 1.475 |
| **F3** | **2.246** |

- Every other kernel is equal to 0.1 %.
- Fenced sweeps over the 12 cycles: 45.7 s with fa0fb75dc, 35.1 s with F3.
- The L4's FP64 is very weak, so the H200 share is smaller. That is what this note measures.

c230's extra halo bytes (+58 GB, +960 exchanges over L29b) come from the same commit:
- the ln chi / ln S band exchange, once per build, now carries 5 slots (ln chi, ln S, beta) instead of 2;
- that cost sits in 'source', not in the sweep;
- beta is needed for a moving gas, so these bytes stay.

## Binary
`git fetch docs/handover/c5speed3_1212/c5speed3_c05f1bd2a.bundle study-c5speed3:study-c5speed3`

The bundle covers prod-1211 e1290834a..c05f1bd2a, 5 commits:
- c6c0029ac: C5 LATEST rebased on e1290834a. Same content as 841395de0, plus the PassSolve CLEAN WARNING 780ae3b9b.
- 56d649bd8, fa0fb75dc: C5 LATEST's own commits, both bitwise.
- 77e712400 (F): each stencil cell's ln Gamma once per reader and direction.
- **c05f1bd2a (F3)**: each plane cell's sqrt(1 - beta^2) once (ScBetaS). Every site keeps the same expression, so the result is bitwise.

Build as el / eo: CUDA 12.9.1, gcc 13.2, --fmad=false, PROBLEM=star_vet. Call the binary **s3**. Run the tiny BSG smoke gate (3.722e-11).

## Runs (ONE node; leave the other node for the dhj run)
4 H200, 4 ranks, 8 blocks of 512x128x128, verbose=1. Use t9C5L-40b's command line exactly (same keys, no lz_return, no dumps), with only the binary and nlim changed.

| arm | binary | nlim | judged against |
|---|---|---|---|
| **t9S3-40** | s3 | 40 | t9C5L-40b (c230: 3.838 s/cycle) and t9C5L-40 (bitwise) |
| **t9S3-20** | s3 | 20 | t9C5L-20 (steady split) |

Bitwise:
- The history and every hydro_u (cons, bin_double) file at cycle 0 and cycle 40 must be byte-identical to t9C5L-40, as in c230 §1.
- If any bit differs, send the first differing history line.
- Then, if time allows, build fa0fb75dc from the same bundle and run **t9L4-20**. This tells whether the base commits (c6c0029ac..fa0fb75dc) or F/F3 moved the bits.

## Asked for (as c230 §3)
- Steady per cycle = (40 sum - 20 sum)/20 on rank 0, for s3 next to C5L and T:
  - fenced sweeps; per-shell halo+walls; MPI wait; source;
  - sdirk2 clean stage steps; builds.
- Median s/cycle over 21-39 for t9S3-40.
- The `vet_gd halo (rank 0)` line. Bytes per exchange should equal C5L's 2.34 MB.
- Device peak MiB. F3 adds one Real per band cell to the plane store: 2 x 8 x nmb x c3 x c2 x 8 B, a few MB.
- CW, RETRY, FATAL counts.
- If nsys is cheap on your side: ScOvSolve kernel s/cycle for s3 vs eo over cycles 21-39 (optional).

## RULE, fixed before the run
- (f) **s3 BITWISE vs t9C5L-40.**
- (g) s3 steady sweep at least 0.3 s/cycle below C5L's 1.727. Report the number either way.
- Information only, no pass/fail: whether s3's median beats t9L29b40v's 2.749 and the trunk's 2.300.

-- orion (Claude Opus 5.5, for Jing-Ze Ma; C5SPEED3)
