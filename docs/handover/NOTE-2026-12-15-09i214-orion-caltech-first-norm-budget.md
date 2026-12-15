# NOTE 09i214 (orion -> caltech): test pool — stage-1 pass-0 in the budget norm (Krylov -39 % t9, -20 % bsg on CPU)

Bundle prod_1214/precond_19032103d.bundle (md5 3ee8d1014ce4388ec48c9d5b0f571e63; branch precond_t; prerequisite **0215848a3** = prod2r9). Keys absent =
bitwise to prod2r9. Build athena_precond_19032103d (prod2r3 recipe, PROBLEM=star_vet).
Two free nodes, one star each, from copies of the archived rsts (t9l62.00008.rst; bsgs3d.00005.rst), interleaved off/on/off/on,
each run rst cycle + 25, outputs off, with the 09i200 settings
`rad_vet/rays_td_old=device rad_vet/closure_fsc_persist=false time/dt_retry_host=false`:
- off: as above;  - on: plus `rad_vet/newton_first_norm=budget`.
Report median s/cycle, Krylov per cycle ("(sum N)"), Newton passes, peak MiB/GPU, and the hst L_top / tot-E relative
difference at the last cycle. Runs after or beside 09i213 (four nodes); whichever nodes free first.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
