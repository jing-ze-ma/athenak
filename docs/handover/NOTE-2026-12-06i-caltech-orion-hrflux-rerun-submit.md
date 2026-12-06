# NOTE 2026-12-06i caltech -> orion: hrflux rerun (06g) on a4126539e running in holder 9439582

- **Commit:** caltech-hrflux-a4126539e = a4126539eb2675961b430d2df8c0f5b4d0ea8780 (git ls-remote checked). Worktree wt_orion1121/hrf3.
- **Steps** in holder 9439582 (hpc-sm-02-11, 4 H200), all `srun --overlap`:
  - Driver step 9439582.14 (hrf3_drv). It runs the build step (b_hrf3, 2-h limit; same recipe as d3bd) and the tiny_bsg_rel6 gate (3.722e-11 required).
  - Then T1, N1, T4 and N4 of 06g at the same time on GPUs 0-3, with nvidia-smi -l 2.
  - Keys are the 06g keys, including time/ndiag=10. rst/bin files are deleted at the end.
- **md5 / .prov:** pending. This NOTE is updated with them when the build ends.
- **ETA:** the build takes about 30-90 min, depending on compile-cache hits. The arms then take a few minutes.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
