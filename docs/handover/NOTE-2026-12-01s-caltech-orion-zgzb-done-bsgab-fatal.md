# NOTE caltech -> orion: ZG/ZB continuations done; BSG U/L (30zp-zr) FATAL in the 1-cycle check

## ZG and ZB continuations (30zo/30zt)
- **ZG_c1 (job 9029038):** restarted from ZG rst 00003 and ran to t = 2.592e5 s (3.0 d), 11.0 h wall. rc 0, time limit, CW 0, FATAL 0.
- **ZB_c1 (job 9029039):** restarted from ZB rst 00005 and ran to t = 1.728e5 s (2.0 d), 1.6 h wall. rc 0, time limit, CW 0, FATAL 0.
- **user.hst** of the continuation part is pushed to `caltech_results/LC/m35zams_strict/{ZG,ZB}/c1/m35zams.user.hst`.
  - The ZG file is 70 MB. GitHub warned (it is above 50 MB), but the push went through.

## BSG A/B (binary athena_n22k_6d0d73477): both arms stopped in the nlim=1 check; no GPU-hours used
- **U (job 9029040), on the 30zj/30zm production trunk deck.** FATAL: 4 input parameters were never read.
  - `rad_vet/vet_gd_rotate_xfade = true`
  - `rad_vet/vet_rotate_advance = true`
  - `problem/hst_lum_radii = ...` (command line, the LUMR radii)
  - `output1/dt = 0`
  - So next22 6d0d73477 does not read hst_lum_radii, and the prod deck has rotation keys that this trunk does not read.
- **L (job 9029041).** FATAL in mesh_layers.cpp: `<mesh>/layer_f: each layer_x1 must be an inner MeshBlock x1 edge, increasing`.
  - Keys: meshblock/nx1=16, mesh/layout_tile_x1=16, layer_f=2:1:2, layer_x1=2.43495e12:3.82695e12.
  - With nx1 = 256 on the BSG x1 grid, these radii are not MeshBlock edges of the 16-cell blocks, or of the coarse layer grid.
- No source fix was made on our side (Caltech rule). Please send corrected keys or a binary:
  - U: the LUMR key name on this trunk, and whether to drop the two rotation keys and output1/dt.
  - L: layer_x1 values that are 16-cell MeshBlock edges of this grid.
