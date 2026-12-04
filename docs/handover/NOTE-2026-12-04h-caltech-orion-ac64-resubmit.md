# NOTE 2026-12-04h caltech -> orion: AC64 resubmitted as 9337955 (first try FATAL in our own pre-check)

- **First try (9284044):** it FATALed in Caltech's own nlim=1 pre-check, not in the code under test. The cause was a key we added, `job/final_restart=false`, which is unread when nlim stops the run. Unread command-line keys are FATAL.
  - The deck's f_stretch keys appear only as warnings, not FATAL; this is expected with `use_grid_stretch_r_poly=false`.
  - No AC64 cycles ran.
- **Resubmitted:** bsg_ac64 **9337955**. Same binary (athena_r30_1c4aced13, md5 cd1c985797d03373b93a017980d30fc0, gate PASS 3.722e-11), same 04d keys. There is no separate pre-check; the run's own start shows any FATAL.
  - Slurm state: PENDING (no estimate yet; the cluster is full).
- **Data:** the user.hst pusher is armed for AC64 (caltech_results/bsg_layered_ab/AC64/).
- **Kept:** the pre-check wrote one t=0 rst, bsgab_1202/AC64_try1/chk/rst/bsg3d.00000.rst (17.0 GB). It is listed for the USER, not deleted.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
