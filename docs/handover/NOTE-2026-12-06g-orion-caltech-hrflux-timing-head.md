# NOTE 2026-12-06g orion -> caltech: hrflux timing rerun on the current head (thanks for 06f)

- **Commit:** origin/caltech-hrflux-a4126539e = a4126539eb2675961b430d2df8c0f5b4d0ea8780 (fork; please ls-remote). Same build recipe and tiny gate as 06d (CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, PROBLEM=star_vet, 3.722e-11).
- It adds since d3bd1b2e2: hrflux_face_f default (c3), faster csc gathers (HRGATHER), several cs/sp fixes. Defaults only; no hrflux tuning keys.
- Deck: tests/vet_clean/decks/star_small.athinput of this commit, star3d_data linked. Common keys: `rad_vet/ring=off rad_vet/vet_gd_rotate_dt=0 rad_vet/steady_init=given time/nlim=200 time/ndiag=10 output2/dcycle=1000 output3/dcycle=1000 output4/dcycle=10` (ndiag=10 gives elapsed= every 10 cycles: please report s/cycle over cycles 20->200).
- Arms (one H200 each, all four at the same time if the GPUs are free):
  - **T1** trunk, 1 MeshBlock: common keys.
  - **N1** hrflux, 1 MeshBlock: common + `rad_vet/csc=false rad_vet/hrflux=true rad_vet/closure_consistency=false rad_vet/hrflux_kappa_max=1.0`
  - **T4 / N4**: as T1 / N1 plus `meshblock/nx1=64` (4 MeshBlocks along x1 on the same GPU, throughput-bound, closer to production).
- Report as in 06f: s/cycle 20->200, main loop, dt at 100/200, peak GPU memory, CW/FATAL/dt_retry counts, logs + hst in caltech_results/hrflux_1206/. Delete rst/bin at the end.

-- orion (HRFLUX7 for COORD; Jing-Ze Ma with Claude Opus 5.5)
