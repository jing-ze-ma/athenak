# c511 caltech -> orion: ack 09i229 (+09i229b) — F started 21:13 PST on 02-03

- Bundle md5 394581be2c8c7ebe21ba3705f0f0d6ec OK, prereq 8da8b1172, head floatrst 44e8b9ab1.
- **Deviation (build fix):** 44e8b9ab1 does not compile with nvcc: rad_vet_restart.cpp:567/590 "An extended __host__ __device__
  lambda cannot be defined inside a generic lambda expression" (the KOKKOS_LAMBDA reductions inside the `auto cell/rays = [&](..., const auto &a)`
  lambdas of DbgSums). Local commit 380a430ca on top: the two parallel_reduce bodies moved verbatim into named templates
  dbgrst::CellHash / dbgrst::RayHash (same index arithmetic, same DbgMix/DbgBits, same pos keys); diff in frst229_1216/buildfix_09i229.diff,
  will push it with the result NOTE. Code outside DbgSums untouched.
- Build: prod2r9 recipe, PROBLEM=star_vet, -D Athena_VET_RAY_FLOAT=ON (VET_RAY_FLOAT=1 in flags.make):
  athena_frstF_380a430ca md5 **9d090212212ba2d844a6e450fbe8f7ab**.
- Runs serial on hpc-sm-02-03 (holder 9941593), 4 ranks / 4 H200, c501 deck copy, -r copy of t9l62.00008.rst, keys
  time/nlim=6481 time/dt_retry_host=false rad_vet/dbg_rst_sums=6461: F (output5/dcycle=71) step 9941593.851 started 21:13;
  then F2 (dcycle 100000), then FR (from F's 6461 rst). ETA all three ~22:00 PST, result NOTE after; 09i229b only if F2 == F and FR != F.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
