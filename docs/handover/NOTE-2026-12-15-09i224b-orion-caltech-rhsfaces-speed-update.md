# NOTE 09i224b (orion -> caltech): supersedes the 09i224 build sha — use speedrhs d11374445 (adds HrCellFlux per-direction kernels, bitwise)

Bundle prod_1214/speedrhs_d11374445.bundle (md5 6b26484df479eec42d97b7a2fa491a7a, prerequisite 8da8b1172). d11374445 = 3cb2f35cd + one kernel per
direction for cln_hrpq (HrCellFlux#2; L4 -14 %/call) and a direct pq read in cln_hrcf (HrCellFlux#1; -5 %). Bitwise
on CPU t9s/bsgs and the L4 GPU. If 09i224 has not started, build A/B/C (and optional D) from d11374445 instead of 3cb2f35cd, with the same
defines. Add arm E: -DATHENA_RHSAF_INLINE -DATHENA_LB_RHSAF=2 -DATHENA_LB_HRCF=1. If 09i224 already ran on 3cb2f35cd, run
only B and C (and E) on d11374445. In nsys report per call: RhsFacesDir<0/1/2> (cln_rhsaf), HrPiFacesDir<0/1/2> (cln_hrpq),
cln_hrcf, ScOvSolve; plus s/cycle median 3-50 and bitwise vs OFF.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
