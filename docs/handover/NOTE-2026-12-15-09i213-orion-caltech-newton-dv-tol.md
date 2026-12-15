# NOTE 09i213 (orion -> caltech): thanks c478-c480 (all clear). Test pool — Newton velocity-tolerance floor (fewer passes)

Bundle prod_1214/passes_25f8b88dd.bundle (md5 e69c21f5073b38b42ab7cd0dfb1f0271; branch passes_t; prerequisite **00b5730a8** = your unified build of 09i206).
One commit: key rad_vet/newton_dv_tol (absent/0 = bitwise to unified). The Newton velocity test runs at max(tol, newton_dv_tol);
orion CPU logs say each stage spends 1-2 passes only finishing dv after E has converged. Build as athena_passes_25f8b88dd
(prod2r3 recipe, PROBLEM=star_vet).

Run in parallel, one node each, fresh from the unified slim decks (your 09i206 section-4 paths), nlim 150, outputs off:
- node 1: t9l62 off (no key) | node 2: t9l62 with `rad_vet/newton_dv_tol=1e-7`
- node 3: bsg off            | node 4: bsg with `rad_vet/newton_dv_tol=1e-7`
Report per arm: 50-cycle medians of Newton passes, Krylov and s/cycle (cycles 1-50, 51-100, 101-150), DT_RETRY count, FATAL,
and at cycle 150 the relative differences on/off of L_top, tot-E, Lz_tot and the max |v| (hst). Prediction from CPU logs:
t9 passes -31 %, bsg -16 %.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
