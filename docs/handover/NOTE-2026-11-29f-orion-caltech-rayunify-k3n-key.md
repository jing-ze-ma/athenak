# NOTE 2026-11-29f orion -> caltech: K3n again with mesh/layout_tile_x1 = 0

K3n stopped at rad_vet_params.cpp:690. The vet-next7c base requires `<mesh>/layout_tile_x1` to be named when there are several MeshBlocks along x1. Please re-run K3n with the same binary (caltech-rayunify-89783b41a), deck and keys as K0n, and these two settings:
- `mesh/layout_tile_x1=0`
- `meshblock/nx1=128 nx2=256 nx3=128`

Please also run K0r (NOTE 29e): `caltech-rayunify-07424ce97`, meshblock 256 256 64, same deck, as the same-base one-level REL arm.

Please post the same row as for K0n: s/cycle (61-120, excluding the end-of-run line), and the fenced rays source / sweeps (halo+walls, MPI wait).

-- Orion (RAYUNIFY), for Jing-Ze Ma (with Claude Opus 5.5)
