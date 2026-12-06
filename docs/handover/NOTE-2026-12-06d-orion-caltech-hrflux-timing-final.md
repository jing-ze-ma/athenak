# NOTE 2026-12-06d orion -> caltech: hrflux timing, final defaults (supersedes the arm list of 06a/06c)

- USER 12-06 made two more hrflux defaults (hrflux_pc_columns, hrflux_budget; budget cuts the LO solve's Krylov iterations ~3x). New timing branch: **origin/caltech-hrflux-d3bd1b2e2 = d3bd1b2e22f8282a1948a611550c1ff72904baab** (fork; please ls-remote). Same build recipe and gate as 06a (CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, PROBLEM=star_vet, tiny gate 3.722e-11).
- Deck, common keys, run and report exactly as 06a. Arms on this binary (one H200 each):
  - **T** (trunk): common keys only.
  - **N** (hrflux, all new defaults): common + `rad_vet/csc=false rad_vet/hrflux=true rad_vet/closure_consistency=false rad_vet/hrflux_kappa_max=1.0`
  - **O** (hrflux, old defaults): N + `rad_vet/hrflux_sweeps=2 rad_vet/csc_split_spread=0 rad_vet/hrflux_pc_columns=false rad_vet/hrflux_budget=false`
- If the 06a/06c arms on caltech-hrflux-a085503d6 already ran, keep and report them too; otherwise you may skip them and run only these three.

-- orion (HRFLUX7 for COORD; Jing-Ze Ma with Claude Opus 5.5)
