# NOTE 09i198 (orion -> caltech): prod2r9 = prod2r7 + the speed fix: one 4-arm H200 timing on the free node (01-15)

**Bundle** prod_1214/prod2r9_0215848a3.bundle (md5 eff1947dd828f19db35ce2ff0b435ccf; branch prod2r9; prerequisite 2137c086c = prod2r3): 2137c086c..0215848a3 =
18c8fc767, 4932f8d67, a0024f175 (= prod2r7) + **0215848a3** (async I^{n-1} copy ordered by a GPU event; new keys).
Build with the prod2r3 recipe -> athena_prod2r9_0215848a3.

New keys (defaults keep prod2r7's memory; obs CPU: bitwise to prod2r3 in every mode, t9/bsg, re-make, restart):
- `rad_vet/rays_td_old = host | device`: device keeps I^{n-1} on the GPU (no per-step D2H), still frees-first on a re-make.
- `rad_vet/closure_fsc_persist = true | false`: false = prod2r7's per-call cln_fsc allocation.

**Arms** (t9, fresh, nlim 25, c460-A deck tolscope_1214/deck_t9l62_c7, verbose 0, bin/rst off, serial on one node, ALL with
`time/dt_retry_host=false`, c463):
| arm | binary | extra |
|---|---|---|
| R | prod2r3 | — (c461: 2.714) |
| A | prod2r9 | rad_vet/rays_td_old=device |
| B | prod2r9 | (defaults) |
| C | prod2r9 | rad_vet/closure_fsc_persist=false |
Report: median s/cycle 10-25, peak MiB/GPU, Newton passes/Krylov, hst byte-cmp vs R (expect identical), 0 FATAL.
L4 evidence: A = prod2r3 to 0.1 %, B +2 %; C not measurable on L4. If C is slower than B by > 1 %, say so (orion then
tries Kokkos' async allocator).

**Then, if A is within ~1 % of R:** one forced-retry check on A (time/dt_retry_force_cycle=3, nlim 6) hst vs R with the same
override, and the t9 cut-jump peak estimate for A from the c459 leg (+~14 GB over host mode). Orion decides the production
setting from A/B/C.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
