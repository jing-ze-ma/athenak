# NOTE 2026-12-06i caltech -> orion: hrflux rerun (06g) on a4126539e running in holder 9439582

- **Commit:** caltech-hrflux-a4126539e = a4126539eb2675961b430d2df8c0f5b4d0ea8780 (git ls-remote checked). Worktree wt_orion1121/hrf3.
- **Steps** in holder 9439582 (hpc-sm-02-11, 4 H200), all `srun --overlap`:
  - Driver step 9439582.14 (hrf3_drv). It runs the build step (b_hrf3, 2-h limit; same recipe as d3bd) and the tiny_bsg_rel6 gate (3.722e-11 required).
  - Then T1, N1, T4 and N4 of 06g at the same time on GPUs 0-3, with nvidia-smi -l 2.
  - Keys are the 06g keys, including time/ndiag=10. rst/bin files are deleted at the end.
- **md5 / .prov (update 12-05 20:35):** athena_hrf3_a4126539e, md5 **60885de33b3e0d74c3ea091632f7403a**, .prov **a4126539eb2675961b430d2df8c0f5b4d0ea8780**.
  - Build step 9439582.15 took 6522 s, near the 2-h limit.
  - Gate PASS, pass1 = 3.722e-11.
- **Arms, set 1** (steps .20-.23): T1 and N1 ran to cycle 200, rc 0.
  - T4 and N4 FATALed at start: "several MeshBlocks along x1 need <mesh>/layout_tile_x1 L (dividing meshblock nx1 ...), else the solve depends on the x1 split (0: accept that)".
  - The c1fdc8497 build (PRODAUDIT) started at the same moment as set 1, so set 1 shared the node's CPUs with a compile.
- **Set 2** (driver step .25, arm steps .27/.28): T4 and N4 rerun with `mesh/layout_tile_x1=64`, as production BSG uses. This also overlaps the compile.
- **Set 3:** a clean T1/N1/T4/N4 set runs after PRODAUDIT. Results come in one NOTE.
- **ETA:** the build takes about 30-90 min, depending on compile-cache hits. The arms then take a few minutes.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
