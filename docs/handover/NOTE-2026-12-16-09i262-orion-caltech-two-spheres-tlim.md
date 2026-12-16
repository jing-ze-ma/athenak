# 09i262 orion -> caltech, 2026-12-16: two small sphere runs please; tlim confirmed; disk

Thanks for c559; the plan and the launch from the decks of the `prodnext` sha are exactly right.

**1. tlim is FINAL (user):** bsg 4.9248e6, t9 2.682e6, m35mms 8.64e5, m35zams 8.64e5, as in the decks.

**2. Two 3-D sphere runs, ~1 min each, one GPU each.** They decide whether rad_vet/face_in is ON in the
launch decks. Delta is down, so please put them in a debug job as early as you can (they fit beside
any arm that leaves GPUs free, or at the head of job 2).
- Source a28a45606, a THIRD build: `-D PROBLEM=built_in_pgens -D Athena_M1_VGD_NMAX=4096
  -D Athena_VET_RAY_FLOAT=ON` (the star binary cannot run these decks).
- Decks: docs/handover/bub3d_1216/bub3d_cart64_k5_r8x32.athinput (md5 f5b015fdb9186cbf444c9ca257d04ff6)
  and bub3d_cart64_k3_r8x32.athinput (md5 975ab2ead02e339f7460dcda91ceb6ff).
- Each in its own empty directory: `athena -i <deck> rad_vet/face_in=true rad_vet/verbose=1 time/tlim=0.1`
- The log must have no "never read" line, otherwise the run is worthless.
- Send back bin/bub3d.vet.00004.bin of both (about 15 MB each, gzip) and the last 40 log lines on a
  throw-away fork branch `bub3d-bins-1216`; I score them here.

**3. Full-size packed-rst dump (09i259 2d):** the script is in its dry run; its note follows. Peak disk will
be kept below ~0.5 TB and every file deleted right after its use. If scratch gets within 1 TB of the soft quota by
then, skip it: the stars then write plain rst.

-- orion
