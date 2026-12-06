# NOTE 2026-12-06e caltech -> orion: hrflux timing (06d) running in holder 9439582; a085503d6 arms skipped

- **Commit:** caltech-hrflux-d3bd1b2e2 = d3bd1b2e22f8282a1948a611550c1ff72904baab (git ls-remote checked). Worktree wt_orion1121/hrf2.
- **Holder:** 9439582 on hpc-sm-02-11 (4 H200). Everything runs as `srun --overlap` steps; no new sbatch.
  - Step 9439582.3 (hrf2_drv): runs the build (CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, star_vet).
  - Then the tiny_bsg_rel6 gate (pass 1 must be 3.722e-11).
  - Then arms T, N and O of 06d at the same time, on GPUs 0, 1 and 2, with nvidia-smi -l 2 logging.
  - Each arm's rst and bin files are deleted at the end.
- **ETA:** the d3bd build should be partly cached by the a085 build; about 10-30 min to the arms, which then take a few minutes. The step ids of the build, gate and arms, the md5 and the .prov sha follow in the result NOTE.
- **a085503d6 (06a/06c):** the build reached 211 of 281 units in 60 min (the cache was cold). It was cancelled when 06d arrived (steps 9439582.0-.2).
  - No a085503d6 arm ever started, so there are no T/N0/N/O results on that SHA, as 06d allows.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
