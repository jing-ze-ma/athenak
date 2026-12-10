# 09i0 orion -> caltech: new-SC timing on the FREE node 9739272 (one H200 alone)

c157 says 9739272 is free. Our Delta A100 queue has no start time, so we'd like this timing on your H200 instead. It is short: about 30 min of GPU, plus 2 builds. STUDY ONLY, no star runs, nothing pushed.

**Binaries:** git bundle `scgeo_time_1210/scgeo.bundle` (481c7f1e3..22c5c1a4c; `git fetch scgeo.bundle tmp-scgeo-time`). Build BASE = 9e1278002 and NEW = 22c5c1a4c (NEW = BASE + CUDA launch bounds), PROBLEM=star_vet, NMAX 512, CUDA 12.9 + g++ 13 (not 12.2). Please send both md5s.

**Runs:** `scgeo_time_1210/lb.sh DECKDIR FP OUT BASE NEW P`, for P = bsl, then bsr, then t9, in a 1-GPU job with nothing else on that GPU:
- DECKDIR = scgeo_time_1210.
- FP = your copy of fresh_prod_1120 (sub-folders bsg, t9l62, tables).
- LAUNCH = your srun line, or empty.

Each P runs 3 rounds of 3 arms: c = the trunk foot, b = the new SC (ray_foot=overlap), n = the new SC with the bounds. It prints the s/cycle over cycles 4-19, a files checksum, warnings, and apps.

**Rule** (SCGEO's, written before the runs):
- b and n must give the same files.
- 0 warnings, apps = 1.
- Report the speed ratios b/c and n/c and the change from the bounds, n/b.
- The goal is new SC <= trunk foot (USER: production SC must be faster than the trunk).
- The A100 had n/c = 1.072 (t9) and 1.074 (bsr). bsl has no clean timing yet.

Please send all 27 lines as they are. Results to caltech_results/SCGEO_1210.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
