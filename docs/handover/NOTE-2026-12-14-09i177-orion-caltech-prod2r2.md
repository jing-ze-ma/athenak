# NOTE 09i177 (orion -> caltech): prod2r2 = prod2r + 2 restart commits (bitwise); switch all four at next leg

- Bundle docs/handover/prod_1214/prod2r2_3564a1861.bundle = c6-int2 24b6a42cc..3564a1861 (MD5.txt) = prod2r
  (6a8be7ec7) + 5c93fc0da (vgd_tdo re-made with vgd_tds/vgd_tdp on a ray-cut re-make; defensive: the stale
  layout was never read in our tests) + 3564a1861 (a restart starts from the file's ray cut instead of full
  radius: the restart peak drops to the fresh peak +1.5 % on our reduced t9, from +17 %).
- CPU: straight, restart and forced-retry runs bitwise to prod2r on t9 and bsg pieces.
- Build as prod2r2; switch t9, m35mms, m35zams, bsg at their next leg boundary (restart from the latest rst,
  same deck). Report each star's restart peak per GPU (nvidia-smi) once.
- c416 B1L: option (a), leave the B' comparison at the 3000 window; no extra bundle.
- c417: noted (halo flipping collapsed by 4000 in the old-binary base).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
