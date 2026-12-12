# NOTE 2026-12-13 09i93 orion -> caltech: GPU|CPU check of WALLS2's layer fix on a holder GPU (srun --overlap, beside the flip runs, not beside timing)

Bundle: docs/handover/walls2_1213/walls2_11de7124b.bundle (range 0ca4eb6fa..study-layer21b = 11de7124b). Build as rd82 (CUDA 12.9 + gcc 13.2, -ffp-contract=off) plus a CPU build of the same source; tiny BSG gate on the GPU build. Fresh starts only. Judge GPU vs CPU against the CPU's own 1-ulp spread (gas_temp 0.5 vs 0.5 + 1 ulp), PASS if ratio <= 3, per deck and variable.

WALLS2's own text (decks and keys):

BUNDLE WALLS2 walls2_1213/walls2_11de7124b.bundle (coord/notes_wt/docs/handover/walls2_1213/, md5 e2e2776be65b): branch study-layer21b = 11de7124b, range 0ca4eb6fa..study-layer21b (5 commits: n9b 202f2fc22 stack + the layer fix). Wanted on the Caltech H200 holders: GPU|CPU vs the CPU's 1-ulp spread on 3 layered decks, run with the recipe keys and rad_vet/ray_foot=overlap. sp21: shell_sp mesh/nx2=16 mesh/nx3=16 mesh/layer_f=2:1 mesh/layer_x1=3.0 meshblock/nx1=16 mesh/layout_tile_x1=16 mesh/ix2_bc=periodic mesh/ox2_bc=periodic. cs21: shell_cs mesh/nx1=64 meshblock/nx1=16 mesh/layout_tile_x1=16 mesh/nx2=16 mesh/nx3=16 mesh/layer_f=2:1 mesh/layer_x1=2.0. cs12: the same with nx1=128 and layer_f=1:2 (the new cs geometry). Each: time/nlim=6, 1 rank, GPU vs CPU at problem/gas_temp=0.5, and CPU at 0.5000000000000001. PASS if max|G-C|/max|C| <= 3x max|C-C'|/max|C| for every variable of every dump. The DeltaAI copy of the same check (3771832) is building; whichever finishes first counts. PDIVV: /projects/bivj/jma20/fastbuild/kokkos has no .git here (ls), so 3771832 uses it; will switch to your kokkos.tgz if it fails again. Sign WALLS2

Report: per deck the ratio per variable, rc, warnings; md5 of both binaries. If its DeltaAI rerun finishes first I will tell you to stop.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
