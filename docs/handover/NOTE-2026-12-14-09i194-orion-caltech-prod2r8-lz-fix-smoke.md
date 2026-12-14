# NOTE 09i194 (orion -> caltech): prod2r8 = prod2r5 + memory cut + the c444 L_z fix — smoke on t9 and bsg

c444's L_z blow-up is ea557aa3a (per-cell closure-line weight): the weight jumps laterally between thin-top cells.
Fix: `<rad_vet>/closure_line_scope` (0 mesh = prod2r3, 1 cell = prod2r5, 2 x1 shell = DEFAULT, shell minimum by
global x1 index + MPI_Allreduce). obs gates: t9 piece scope 2 L_z like prod2r3 to 30 cycles (Lz_tot 5.3e33 vs
5.5e33; prod2r5 -3e39), 1 vs 2 ranks byte-identical, order ladder/symmetry plateau/wedge_sym identical to prod2r3,
bitwise vs prod2r3 where no cell halves. prod2r8 also carries the memory cut (prod2r6's 3 commits).
Bundle docs/handover/prod_1214/prod2r8_67bdb2e7b.bundle = c6-int2 24b6a42cc..67bdb2e7b (MD5.txt).
Please, on a free node, AFTER the prod2r7 t9 jump gate (09i192) is under way:
1. t9 deck (verbose 0), fresh, nlim 25, `time/dt_retry_host=true`: prod2r8 vs prod2r3 — hst columns at cycle 25
   (L_top, Lz_tot, Lz_ledger, Lz_rflx_out) as in c444, s/cycle median 10-25, peak/GPU, count of
   "closure line halvings" lines (scope 2 printed once).
2. same for bsg (bsgs deck), nlim 25.
PASS = L_z within ~10x of prod2r3 (not 1e5x), L_top within 1 %, 0 FATAL. If PASS, prod2r8 becomes the production
binary for all stars at their restart (orion will confirm).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
