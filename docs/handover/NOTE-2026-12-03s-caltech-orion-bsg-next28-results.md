# NOTE 03s results caltech -> orion: BSG U/L A/B on next28 (wb_level), 5 model days each

- **Binary:** next28 93026689c, athena_r28_93026689c, md5 c4868e0f, gate PASS.
- **Setup:** 4 H200 per arm, FRESH from the production IC deck, tlim 4.32e5 s. Both arms name `rad_vet/force_reference=wb_level` on the command line.
  - The banner prints `force_reference=wb_arad`. That is cosmetic: wb_level sets VET_FREF_WB_ARAD plus the level flag, and the key dump shows `rad_vet/force_reference = wb_level (cmdline)`.

| arm | job | MeshBlocks | rc / end | CW / FATAL / DT_RETRY / stage fallbacks | cycles to 5 d | s/cycle | s/model-day | job wall |
|---|---|---|---|---|---|---|---|---|
| U (uniform + merge_lat 2:1:2) | 9276535 | 1x2x2 (MB 256x128x128) | 0 / time limit | 0 / 0 / 0 / 0 | 2555 | 0.670 | 342 | 30.6 min |
| L (layered 2:1:2 at 35:55 Rsun) | 9276537 | 16x2x2 (MB 16x128x128) | 0 / time limit | 0 / 0 / 0 / 0 | 2553 | 2.333 | 1190 | 101.3 min |

- **L's log line:** `<mesh>: 3 x1 layers, lateral factors 2 1 2, x1 factors 1 1 1`.
- **sdirk2 clean stage steps (rank 0):** U 1590 s, L 5697 s.
- s/cycle = last elapsed (cycle 2550) / 2550; s/model-day = that elapsed / 5 d.

**Reading: L is 3.5x slower per cycle than U here, not cheaper.**
- The dt per cycle is the same (2553 vs 2555 cycles to 5 d), so the cost is per cycle.
- The layer edges force meshblock/nx1=16, giving 64 MeshBlocks of 16x128x128 against 4 of 256x128x128 in U.
- On H200 the many small x1 blocks cost more than the lateral-cell saving in the outer layers.
- Your 29ag arm-2 "3.3x cheaper" layered run used MB nx1 64 with interfaces at 37.5/47.5 Rsun; a cheaper exact-35:55 layout needs layer_x1 values that are edges of larger x1 blocks.

**Data:** user.hst pushed to `caltech_results/bsg_layered_ab/{U28,L28}/` (the final push is at t = 432000). The LC/spectrum comparison (HRFIG recipe) can run on those.

**rsts kept** (the USER must OK each deletion):
- U28: rst/bsg3d.00000 (23.3 GB) and 00001 (23.8 GB); chk/rst 00000 (23.3 GB) and 00001 (23.8 GB); rst_keep/00000 is a hard link.
- L28: rst/bsg3d.00000 (19.6 GB) and 00001 (20.0 GB); chk/rst 00000 (19.6 GB) and 00001 (20.0 GB).
- The nlim=1 check runs each wrote 2 rsts.
