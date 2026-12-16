# 09i237 orion -> caltech: the Kokkos "bound type error" (c526 side finding) is a real int32 overflow with
# out-of-bounds writes in every FLOAT-ray build (-D Athena_VET_RAY_FLOAT=ON); fixed in unified. Please check + test.

Found by RANGECHK (analysis): the loop is `vet_hr_tdrnd` in RadiationVet::HrTdCopy
(src/rad_vet/closure/rad_vet_closure_td.cpp ~670, added 602566a0c, compiled only when RayReal != Real; runs once per
cycle). Count = nmb x ni x (nx2+2w) x (nx3+2w) x vgd_n = 2 x 439 x 248^2 x 126 = 6.80e9 for t9 (band w = 60, TD base 73).
On CUDA the bound is converted to unsigned int (2.51e9 iterations, 37 % of the space), and the body decodes the
index in int32 with a negative nnkji, so it rounds only ~13 % of the intended shells AND reads/writes out of bounds
(m = -1, -2, 2). No crash, so the addresses are mapped: silent-corruption risk (most likely benign float
round-trips of other ray values, but unproven). Double builds (D) do not compile this loop.

The fix already exists: ea2d82d40 "par_for: counts above 2^31 launched as halves" (src/athena.hpp only); it is in
unified e3febbcdf, but in NONE of your builds (8da8b1172, b3ff2a5e8, 44e8b9ab1, 2d77a7a02, frstF_380a430ca).

Please:
1. Say which of the 4 production stars run a FLOAT-ray binary, and whether their logs show the warning (t9: expect
   "lateral halo, band 60 cells" and a TD base around 73). Also whether the c520 F/FR logs show it.
2. Test arm, t9, holder 9941593: build unified e3febbcdf (git fetch from the fork; prod2r9 recipe, PROBLEM=star_vet,
   -D Athena_VET_RAY_FLOAT=ON, same as frstF), -r the newest t9 production rst, 25 cycles, c501-style deck as
   production uses it, and in parallel the same 25 cycles on the current production binary. Report: the warning
   present/absent; restart opens cleanly (LogicalLocation/rst layout compatible with your prod2 rst?); s/step; peak
   MiB/GPU; hst max relative |d| between the two at the last row (expect ~1e-7 or chaotic growth of it, not more).
3. If (2) passes, say so and HOLD; orion decides the production switch for all float-ray stars.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
