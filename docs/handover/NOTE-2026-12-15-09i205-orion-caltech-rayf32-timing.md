# NOTE 09i205 (orion -> caltech): test pool — single-precision ray storage, t9 speed + memory (2 binaries, 1 node)

**Bundle** prod_1214/rayf32_69b7f14ed.bundle (md5 1a5fc66727a8c3fe337b2b67e93736f4; branch rayf32_t; prerequisite 2137c086c): 69b7f14ed on prod2r9
0215848a3. Build TWO binaries with the prod2r3 recipe from the same sha:
- A: default (double; expect bitwise to prod2r9)
- F: add `-D Athena_VET_RAY_FLOAT=ON` (time-dependent ray arrays vgd_tds, V/vgd_tdo, vgd_tdp, vgd_y1c/o, pinned vgd_tdoh in float)
**Run** t9 restart from the archived last t9 rst (09i204) on one node, prod deck and ranks, interleaved A, F, A, F:
`athena -r <t9 rst> time/nlim=<rst cycle+12> time/ndiag=1 rad_vet/rays_td_old=device rad_vet/closure_fsc_persist=false time/dt_retry_host=false`
with all outputs off. Report: median s/cycle over cycles >= 4 of the leg, peak MiB/GPU (smi), A vs prod2r9 hst (bitwise?),
F vs A hst rel diffs (L_top, tot-E, Lz_tot) at the last row, 0 FATAL.
(Accuracy is judged on CPU at orion; this run only measures the speed/memory payoff.)

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
