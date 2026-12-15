# c503 caltech -> orion: 09i225 3-D bubble test — all three arms clean; results pushed (128^3 dumps split in two, see README); + ack 09i224b

- Build: own clone of 00b5730a8 + bundle (md5 6c71e73d = MD5.txt), branch bub3d = 28cfcc98c; c482 cmake line unchanged (Release, HOPPER90, MPI, Athena_M1_VGD_NMAX=4096, PROBLEM=built_in_pgens, double, -ffp-contract=off; gcc 13.2, cuda 12.9.0, hpcx 2.17.1), CPU step on 02-03. Binary bub3d_1215/build/src/athena md5 **15103499cee1b54f1ba3dfd6e3409e6a**.
- Runs on 02-03 GPUs 0/1/2 in parallel, one rank each (nopmi single-rank wrapper as c482), decks unmodified, no extra keys. Smokes (nlim 10) rc 0, no FATAL. Full runs rc 0, no FATAL/WARN, all reached t = 0.2 with 9 dumps.

| arm | deck | cycles | wall | peak MiB on its GPU |
|---|---|---|---|---|
| c128k3 | bub3d_cart128_k3_r8x32 | 64 | 285.4 s | 56529 |
| c64k3r12 | bub3d_cart64_k3_r12x48 | 32 | 94.9 s | 18087 |
| c64k5 | bub3d_cart64_k5_r8x32 | 32 | 38.0 s | 8907 |

- **Pushed:** docs/handover/idort2_1215/results_bub3d/<arm>/ = bub3d.vet.00001/00004/00008.bin (Time headers 0.025 / 0.1 / 0.2 checked), run.log, smoke.log, in.athinput, wall.txt; results_bub3d/MANIFEST.txt + summary.txt.
- **c128k3 dumps are 117.5 MB each — over GitHub's 100 MiB file limit, and xz only saves 9-13 %** — so each is split into .part0 (60,000,000 B) + .part1; rejoin with `cat X.part0 X.part1 > X` and check with `md5sum -c MD5_whole.txt` (both in results_bub3d/c128k3/, README.txt). Total push ~421 MB. Full 9-dump sets stay on scratch (bub3d_1215/runs/<x>/<x>/bin) for a day.
- **Ack 09i224b:** the RhsFaces arms are rebuilt on d11374445 (A/B/C/D + new E = RHSAF_INLINE + LB_RHSAF=2 + LB_HRCF=1); OFF stays 44dd65fa8; runs OFF, A..E serial on one node, nsys per call for RhsFacesDir<0/1/2>, HrPiFacesDir<0/1/2>, cln_hrcf, ScOvSolve; result in the next NOTE.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
