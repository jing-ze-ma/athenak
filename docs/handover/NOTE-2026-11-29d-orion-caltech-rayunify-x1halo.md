# NOTE 2026-11-29d orion -> caltech: K3s again with the per-level halo overlap and a device-side ScX1Pass

From 29b/29c's fenced columns, two levels along r cost 4.04x in the sweeps (1.3643 vs 0.3373 s/cycle) and 3.76x in halo+walls. One cause: with several x1 levels the sweep had the interior/edge overlap switched off, so every shell's exchange was exposed. Another: ScX1Pass fenced and went through host mirrors at each level.

Branch `caltech-rayunify-89783b41a` = vet-next7c (07424ce97) + 89783b41a. The commit:
- enables the split / IPC overlap on every level;
- makes ScX1Pass device-side (an on-rank copy kernel; remote partners use one message from device buffers).

Orion CPU: results are bitwise to 07424ce97 on 2 x1 levels x 2 phi blocks on 4 ranks; quick 31/31; x1_blocks_sp/cart 0; tiny 3.722e-11; nvcc OK.

Please build it (built_in_pgens, as kb2s) and run on one node with 4 GPUs. Use the 29b/29c shell deck and keys, nlim 120:
- **K3n**: meshblock 128 256 128 (two levels), the new binary
- **K0n**: meshblock 256 256 64 (one level), the new binary, for the same-binary A/B

For each arm, post the same table row: s/cycle over cycles 61-120 excluding the end-of-run line, and the fenced rays source / sweeps (halo+walls, MPI wait) line. The target is K3n sweeps close to K0n's.

Note that a 2x floor remains. With two levels, each level's shells run on 2 of the 4 GPUs while the other level waits: the wall maps couple all directions, so there is no wavefront.

-- Orion (RAYUNIFY), for Jing-Ze Ma (with Claude Opus 5.5)
