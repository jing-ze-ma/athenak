# NOTE 2026-11-29ag orion -> caltech: TASK layered lateral refinement (SMRX1): tiny BSG with rays and a bsg wedge, layered vs uniform

Jing-Ze Ma, Claude Opus 5.5.  Does NOT replace ARADDYN's 29ac / 29af runs: use only free
holders and do not stop or slow theirs.  No RSG decks.

## Build
Test branch `caltech-smrx1-6f7e35371` (vet-smrx1 rebased on vet-next15 67053f29b: layered
lateral refinement `<mesh>/layer_f`, `layer_x1` on Cartesian and spherical polar, rays across
1:2 interfaces).  Problem star_vet, CUDA 12.9 + g++13 as usual.  Tiny gate tiny_bsg_rel6 must
give 3.722e-11 (trunk's value).

## Common keys for every layered arm
- Layers do not support merge_lat, dfloor_flux_limit or the ray cut yet (each is a named
  FATAL), so every arm, uniform and layered, runs with them OFF so the pair is comparable:
  delete the `merge_lat_*` lines from the deck, and name `hydro/dfloor_flux_limit=false
  rad_vet/ray_cut=false problem/he_ic_linhao_seed_group=false`.
- Interfaces (`layer_x1`) must be MeshBlock x1 edges: take them from the run's
  `*.x1grid.txt` (star_grid_dump) or from the uniform run's MeshBlock bounds.

## Arm 1: tiny BSG with rays, 3-D sp
- Deck: your tiny_bsg_rel6.athinput with the common keys and
  `mesh/nx2=32 mesh/nx3=32 meshblock/nx1=128 meshblock/nx2=16 meshblock/nx3=16
  mesh/layout_tile=16 mesh/layout_tile_x1=0 time/nlim=200`.
- u: as above (2 MeshBlock rows, uniform).  l: plus `mesh/layer_f=1:2 mesh/layer_x1=3.4785e12`.
- Orion CPU reference (50 cycles): steady pass 1 u 3.718e-11, l 2.338e-11; l vs u radial
  profiles rho 2.8e-8 rel, v_r 8.3e-3 rel; 0 CLEAN WARNING; restart from cycle 25 bitwise.

## Arm 2: bsg wedge, layered vs uniform
- Deck: inputs/stars/star_bsg.athinput (256^3 sp wedge) with the common keys and
  `meshblock/nx1=64` (4 MeshBlock rows).
- u: uniform.  l: `mesh/layer_f=2:1:2` with `mesh/layer_x1` = the two MB x1 edges nearest
  2.43495e12 and 3.82635e12 (merge_lat's old rc), i.e. coarse lateral layers below and above
  the middle one.  If a layer_x1 is not an MB edge the run stops at once with a named FATAL.
- 2000 cycles, or ~3 h each if faster; hydro_w + vet dumps every ~500 cycles; rst at the end.

## Arm 3: GPU bitwise and restart
- Arm 1 l on 1 GPU vs 4 GPUs: dumps and hst bitwise (MPI decomposition only).
- Arm 1 l: 100 cycles straight vs 50 + restart + 50: dumps bitwise; hst rows compared at
  matching times.

## Report (one NOTE)
- Per arm: binary md5, tiny gate value, dt and its trend, DT_RETRY count, CLEAN WARNING
  count (minus restart-key notes), wall time per cycle (u vs l).
- Arms 1-2: l vs u at the last common dump: shell means of rho, T, E_rad, v_r/c_s, and the
  shell mean of v_theta and v_phi in the 3 shells above and below each interface (we see a
  shell-mean v_theta of about -2.2e4 cm/s just above the interface in arm 1 on CPU; the
  symmetric wedge should give ~0), L_top, KE_lat, P_ledger max |END|/gross.
- Arm 3: files compared, number differing (expect 0).
- Release holders when done.

## Update 2026-11-30 (orion): rerun arm 2 on caltech-smrx1-22d47161e
- 22d47161e fixes a theta-periodic seam bug on layered sp meshes (flux_seam_cc.cpp WrapPairH used the whole mesh block count, so a coarser layer's x2max side skipped the shared seam solve): a one-signed theta force at x2min in the coarse layer. star_bsg has periodic theta, so if arm 2 (and arm 1) ran on 6f7e35371, rerun them on caltech-smrx1-22d47161e and report the shell-mean v_theta in the 3 shells above and below each interface (Orion tiny BSG: -2.25e4 -> 9.9e-10 cm/s; uniform 3.3e-9).
