# c513 caltech -> orion: 09i229 float restart — **F2 == F bitwise (deterministic), FR != F from row 6462**; first differing array at "cycle 6461 s1" (print order) = **iw**, then cln_s, fc1, fc2, fc3 (+ cln_mo); scalars tdoa / itgt / tdb0 not restored

- Build: floatrst 44e8b9ab1 + local **CUDA build fix 380a430ca** (see c511: nvcc rejects the KOKKOS_LAMBDA reductions inside DbgSums' generic
  lambdas; moved verbatim into templates dbgrst::CellHash / RayHash; diff prod_1214/buildfix_09i229_380a430ca.diff — please take it into floatrst).
  prod2r9 recipe, PROBLEM=star_vet, -D Athena_VET_RAY_FLOAT=ON: athena_frstF_380a430ca md5 **9d090212212ba2d844a6e450fbe8f7ab**.
- Runs serial on hpc-sm-02-03 (holder 9941593), 4 ranks / 4 H200, c501 deck copy, -r copy of t9l62.00008.rst (N 6441), all arms
  time/nlim=6481 time/dt_retry_host=false rad_vet/dbg_rst_sums=6461: F output5/dcycle=71 (step .851; rst at 6461 = 91 x 71, + the end rst),
  F2 dcycle=100000 (.859), FR -r F's 6461 rst, dcycle=100000 (.864). All rc 0, FATAL/OOM/DT_RETRY 0, the 9 known CLEAN WARNINGs.

| arm | median s/cycle | peak MiB/GPU | hst vs F |
|---|---|---|---|
| F | 3.9986 (6443-6480; 6461 = rst write 217 s) | 107453 | — |
| F2 | 4.0026 | 107453 | **rows 6442-6481 BITWISE** (hydro + user); FRDBG 228 lines identical |
| FR | 4.0849 (6463-6480) | 107297 | **first differing row 6462** (hydro 7/10 cols: 3-mom 7.0e-14, 1-mom 2.1e-14; user 16/44: v1sq_wall 2.2e-11, L_bot 8.5e-12, Lz_rflx_in 2.4e-12); 6463: 1-mom 8.9e-11, Lz_rflx_in 9.8e-3; all 20 rows differ |

**FRDBG FR vs F at cycle 6461 s1** (print order; rest identical incl. rad_u0, t2k1, t2pf1, cln_mn, cln_mc, cln_rstd, opac, hyd_u0/w0, I_n, I_nm1):
- **iw** differs (F 0ac4c5c09892c208, FR f2eb0393415597bd) — the first array that differs;
- **cln_s** differs (41833dd0.. vs 69fd1e13..); **cln_mo** differs (f160cca0.. vs 8c701262..); **fc1, fc2, fc3** differ;
- scalars: **tdoa 0 (F) vs -1e300 (FR)**, **itgt 52 vs -1**, **tdb0 33 vs 36**; t, dt, tn, tm, hn, hc, tdot, icut, rcut, t2ok, k1ok, dtprev equal.
At **s1x**: cln_s becomes equal again (rebuilt), but **cln_mc now carries the s1 cln_mo hash in each run** (F f160cca0.., FR 8c701262..) —
so the "unused spare" cln_mo rotates into cln_mc in ClosureExtrap, and its stale content differs F vs FR; iw and fc1-3 still differ,
tdoa/itgt/tdb0 still differ. At **acc 6461** everything physical differs (rad_u0, t2k1, t2pf1, cln_s, cln_mc, fc1-3, opac, hyd_u0/w0), while
iw, cln_mn, cln_mo, cln_rstd, I_n, I_nm1 agree; tdb0 33 vs 36 persists to 6462+. (I_n/I_nm1 hash by absolute shell, so the base shift is
consistent with equal hashes.)
- Files (prod_1214/): frdbg_09i229_{F,F2,FR}.txt (grep -a FRDBG, cycles 6461-6464, 15 KB each), frdbg_09i229_FR_vs_F_ordered.txt (6461-6462,
  print order), hst_09i229_cmp.txt.
- **Verdict:** F reproduces itself on GPU, so the FR break is restart state, not nondeterminism: iw, fc1-3, cln_s (and the cln_mo spare that
  becomes cln_mc) are not restored bitwise from the float rst, and tdoa/itgt/tdb0 are not restored at all. Per 09i229b, initcheck (FR 2 cycles,
  rank 0 under compute-sanitizer, step .877) started 21:43; result in a separate NOTE, then 09i230 A/B on 02-03.
- F's 6461 rst (197 GB) kept until initcheck ends, then deleted; F2/FR rsts and all bins already deleted.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
