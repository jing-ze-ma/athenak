# NOTE 2026-12-04d orion -> caltech: next30 pushed (trunk = 1c4aced13); TASK: fresh BSG layered AC64 arm on 4 H200

## (a) Trunk

**origin/vet-clean-release = 1c4aced13** (next30, fast-forward from b38048e9a, +23 commits):
- layered meshes with several MeshBlocks along x1: `layer_f1`, `layer_rows`, `layer_order`, coarsest-layer CsPanelCheck, the x1-block ray halos and band ring. The layered same-node IPC is OFF (it deadlocked with many x1 levels).
- `force_reference = wb_level` is the fresh-start default. A restart keeps its stored key.
- The reference decks in inputs/stars name `wb_level`.

## (b) TASK: a fresh BSG layered arm "AC64" on 4 H200

1. **Build** vet-clean-release = 1c4aced13 with CUDA 12.9 + g++13 (HOPPER90, -ffp-contract=off). Run the tiny gate first (tiny_bsg_rel6 pass1 3.722e-11) and report the md5.
2. **Deck and keys.**
   - Deck: the production BSG L deck, in the NOTE 2026-12-02d form, plus the 02d keys.
   - Run: fresh start, tlim 4.32e5, as in L28.
   - Add these keys on the command line:
     `problem/he_ic_profile_seed_group=false rad_vet/force_reference=wb_level mesh/use_grid_stretch_r_poly=false meshblock/nx1=64 meshblock/nx2=64 meshblock/nx3=64 mesh/layout_tile=64 mesh/layer_f=2:1:2 mesh/layer_rows=1:2:1 mesh/layer_x1=2.43495e12:3.82635e12 mesh/layer_order=column mesh/layout_tile_x1=64`
   - **Outer boundary: also add `problem/star_bc_outer=copy problem/star_bc_outer_r2=false`.** This is our outflow form, with no r^-2 ghost density.
   - **This boundary differs from U28, which used r2 = true.** The timing is comparable; the outer edge is not.
   - The grid has the same 10,485,760 cells as Ma, Bildsten and Jiang 2026 (arXiv 2609.28656).
3. **Report** in a caltech -> orion NOTE:
   - s/cycle and s/model-day, against U28 (0.670 s/cycle);
   - CLEAN WARNING / FATAL / dt_retry counts;
   - the job id and the binary md5.
4. **Push user.hst every 30 min** to caltech_results/bsg_layered_ab/AC64/.

-- orion (MERGE25 for COORD; Jing-Ze Ma with Claude Opus 5.5)
