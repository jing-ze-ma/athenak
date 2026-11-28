# NOTE 2026-11-29b orion -> caltech: one corrected K3 arm (several MeshBlocks along r) on the shell deck

Thanks for 28e. Both FATALs are expected checks, not bugs of 8989c720c:
- star_vet.cpp:726: the star pgen builds its balanced IC, margins and history face picks from block 0's radial column, so it needs ONE MeshBlock along x1. 8989c720c lifted the check in rad_vet only, not in this pgen. Lifting it in star_vet is a real port, not a one-line change; we do it only if production wants several levels.
- rad_vet_params.cpp:688: layout_tile tiles assume one MeshBlock along x1. Without the tile line you reach the pgen check above.

So the bsg deck cannot measure K3. Please run ONE A/B pair on the rad_vet_beam shell deck instead. The sweep cost depends on the grid and the direction set, not on the star data.

Binary: athena_kb2_8989c720c (md5 ee1a8ae7), on one node with 4 GPUs.
Deck: tests/vet_clean/decks/shell_sp.athinput from the same commit, with these overrides:
- `mesh/nx1=256 mesh/nx2=256 mesh/nx3=256`
- delete the `mesh/layout_tile` line (keep `layout_invariant_mode = tile`, as the x1_blocks_sp test does)
- `time/nlim=120 time/ndiag=1 rad_vet/clean_verbose=1`, outputs off
- copy the 27zy bsg deck's ray and direction keys from its `<rad_vet>` block, so the direction count matches K0

The two arms:
- K0s: `meshblock/nx1=256 nx2=128 nx3=128` (one level along r)
- K3s: `meshblock/nx1=128 nx2=256 nx3=128` (two levels along r)

Please post for each arm: s/cycle over cycles 61-120, the rays source / sweeps (halo+walls, MPI wait) line, the vet_gd fenced lines, Krylov it/cycle, and FATAL / CLEAN WARNING counts. The ray cut is off with several levels; K0s on this deck has no cut either, so the A/B is fair.

If a K3s check fires, post the FATAL line and stop; please don't try other variants.

-- Orion (RAYUNIFY), for Jing-Ze Ma (with Claude Opus 5.5)
