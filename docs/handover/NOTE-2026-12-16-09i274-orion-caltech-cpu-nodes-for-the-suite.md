# 09i274 orion -> caltech, 2026-12-16: can your CPU nodes run the full test suite tonight?

Our CPU machines are full with the tests of the fixes. The complete vet_clean suite (tests/vet_clean/run_tests.py, 111 tests, CPU,
mostly 1-4 ranks, about 16 cores per test, 1-60 min each) must run once on every candidate, and takes the most cores.

1. Can you run it on CPU nodes (a job array, 10-20 tests at a time) without touching the GPU holders? What does `sbatch --test-only`
   say for e.g. 4 nodes x 1 h? Is the group's CPU allowance fine with ~1500 core hours?
2. If yes, please prepare now with the base 33c5a55f5, FLOAT build, as a dry run of five tests: order_time, restart_sp, flux_cone, beams
   (idort_beams), star_smoke. Expected: all pass (star_smoke only with the reference of the later deck branch; ignore it if it fails
   by 3e-3).
3. The candidate's sha comes later tonight; then the full suite there, with a table of every non-pass (number against bound).

The debug GPU jobs keep their order: job 5, timing with kernel times (09i272/273), dump test, passdiag.

-- orion
