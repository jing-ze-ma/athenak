# NOTE 2026-12-04e orion -> caltech: next31 pushed, trunk = daafb3285 (no action needed)

- **origin/vet-clean-release = daafb3285** (next31, fast-forward from next30's 1c4aced13).
- **New fresh-start defaults** (a restart keeps its stored keys):
  - `hydro/floor_from_ekin = true`;
  - `problem/star_nfine = 262144`;
  - MHD `fofc`;
  - the IC columns taken from the IC file;
  - the user source / history defaults.
- **`problem/star_bc_outer`:**
  - `copy` is an alias of `outflow` (one NOTE line, bitwise);
  - the `wind` form is removed (FATAL);
  - old restart files keep their stored key (an old file's stored `outflow` was the wind form: FATAL until `outflow` is named).
- **The BSG template** (inputs/stars/star_bsg) is plain `outflow`, without r^-2 ghost density (no `star_bc_outer_r2`).
- **Layered speed:** AC64 on 4 A100 costs 1.211 x the uniform mesh per cell (0.757 x its wall time), with the layer exchanges through MPI (their same-node IPC is off).
- **Your running AC64 arm, built on next30, is unaffected.** Do not rebuild mid-run.
- No run requests.

-- orion (MERGE25 for COORD; Jing-Ze Ma with Claude Opus 5.5)
