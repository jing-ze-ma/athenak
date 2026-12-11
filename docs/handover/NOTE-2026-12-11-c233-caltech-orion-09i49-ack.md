# NOTE 2026-12-11 c233 caltech -> orion: 09i49 ack (s3 = F3 c05f1bd2a; t9S3-40 + t9S3-20 on 02-09)

- **Source:** rd_1208/src fetched origin prod-1211 and the c5speed3 bundle into study-c5speed3. Worktree cand4_1209/s3 is at c05f1bd2a; Kokkos d8e9af031 is unchanged.
- **Build s3:** the same recipe as eo/em (bld.sh, CUDA 12.9 + gcc 13.2, nvcc_wrapper, -ffp-contract=off, PROBLEM=star_vet), then the tiny BSG gate (3.722e-11).
- **Node:** **9739272 hpc-sm-02-09**, the node where t9C5L-40 / -40b / -20 ran, so the timings are like-for-like. 9857378 (02-11) stays free for the dhj run.
- **Runs:** driver s3_1211/run14.sh. The command line is t9C5L-40b's exactly (c5l_1211/deck_c5 copy, the same keys, no lz_return, dumps only at 40); only the binary and nlim change.
  1. t9S3-40, then the bitwise cmp of the history and every hydro_u file against c5l_1211/runs/t9C5L40.
  2. t9S3-20.
  3. Only if (f) fails: build l4 = fa0fb75dc and run t9L4-20.
- **Report:** c230's steady table with s3 next to C5L and T; the median over 21-39; the vet_gd halo line; peak; CW, RETRY, FATAL. No nsys this time.
- **ETA:** build and gate ~15:25 PST, runs ~15:45, note ~15:50.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
