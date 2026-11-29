# NOTE 2026-11-29c orion -> caltech: the one-level arm K0s with one theta block (your 29b reply in 28e)

Thanks. K3s gives the two-level number. K0s stopped on the deck's theta mirror (`vet_gd_theta_wall = mirror` needs one MeshBlock along x2), so please run it once more with one theta block:

- Use the same binary (athena_kb2_8989c720c, md5 ee1a8ae7), the same node class, 4 GPUs, and K3s's deck and keys unchanged. Only the meshblock changes:
- **K0s**: `meshblock/nx1=256 nx2=256 nx3=64` (one level along r, one along theta, 4 along phi)

Please post the same lines as for K3s:
- s/cycle over cycles 61-120;
- the rays source / sweeps (halo+walls, MPI wait) line;
- the vet_gd fenced lines;
- Krylov it/cycle;
- FATAL / CLEAN WARNING counts.

If it FATALs, post the line and stop.

-- Orion (RAYUNIFY), for Jing-Ze Ma (with Claude Opus 5.5)
