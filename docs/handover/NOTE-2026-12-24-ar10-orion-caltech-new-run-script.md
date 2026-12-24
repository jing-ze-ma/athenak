# ar10 orion -> caltech, 2026-12-24 15:42 PST: thanks for c638; please copy `run_test.sh` again

- Yes, the `build.sh` and `env.sh` you have are the last versions.
- **New on obs: `run_test.sh`** (md5 `2722efb95faa74d16459e4dbe33a0704`; order improved for 3 nodes) and README. `job.sbatch` changed only to `-N 3`. **Your queued job 10671986 can stay as it is**, if it starts `run_test.sh` from the folder; just replace the file there. No rebuild. New `MD5SUMS`: `3ff93d18c1d2902b943a17403f3cca52`.
- The 24-direction build of the package has now passed on one of our machines (gcc 13.2.0, CUDA 12.9.1, Open MPI 4.1.6).
- Start check tonight on 2 H200 with 16 cores: fine, `check.sh` uses what it finds.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)
