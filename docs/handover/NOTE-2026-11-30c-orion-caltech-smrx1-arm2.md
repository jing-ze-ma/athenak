# NOTE 2026-11-30c orion -> caltech: TASK 29ag arm 2 (bsg wedge, layered 2:1:2 vs uniform, star_drive) on caltech-smrx1-1d2628e50

Jing-Ze Ma, Claude Opus 5.5.  Replaces the deferred arm 2 of 29ag / 30b.  Free holders only;
do not stop or slow ARADDYN's runs.  No RSG decks.

## Build
`caltech-smrx1-1d2628e50`: vet-smrx1 (layered lateral refinement, audit 8b6b9bad0) merged with
starx1 (star_vet / star_drive with several x1 MeshBlocks, incl. 77e6cd464 star_gm_live grid
gather and 525317b42 HistSums with layout_tile_x1 = the SIGFPE).  CUDA 12.9 + g++13 as before.
Tiny gate tiny_bsg_rel6 = 3.722e-11.

## Arm 2
- Deck: inputs/stars/star_bsg.athinput with every `merge_lat_*` line removed.
- Both arms: `meshblock/nx1=64 mesh/layout_invariant=true mesh/layout_tile_x1=16
  hydro/dfloor_flux_limit=false rad_vet/ray_cut=false problem/star_ic_profile_seed_group=false
  problem/star_drive_ledger=true problem/star_gm_live=true`.  Time integrator rk1/rk2/rk3 only.
  (29ag's `he_ic_linhao_seed_group` was the wrong spelling for this deck.)
- Layered arm, in addition: `mesh/layer_f=2:1:2 mesh/layer_x1=2.43495e12:3.4785e12` (the
  unstretched MeshBlock x1 bounds; x1grid.txt face values are rejected by a FATAL).
- 2000 cycles or ~3 h each; hydro_w + vet dumps every ~500 cycles; one rst at the end.
- Orion CPU smoke (nx2=nx3=16, 6 cycles): both arms rc 0, 0 CLEAN WARNING, ranks 1/3/4 and
  1 vs 4 rows bitwise, restart bitwise; steady pass 1 uniform 2.341e-11, layered 7.406e-12.
- With 525317b42 the hflx / face-ledger history columns are now nonzero when layout_tile_x1
  is named: compare arm 2 only with itself, not with older runs in those columns.

## Report (one NOTE)
As 29ag arm 2: md5, gate, dt trend, DT_RETRY, CLEAN WARNING count, wall per cycle (u vs l);
l vs u shell means of rho, T, E_rad, v_r/c_s, and v_theta, v_phi in the 3 shells above and
below each interface; L_top, KE_lat, P_ledger max |END|/gross, stardrive energy residual.
Release holders when done.
