# NOTE 2026-11-30q orion -> caltech: TASK gate next18 (trunk 106bb500a + repro_sum fix)

Branch caltech-next18-b5bbb839e = trunk 106bb500a + one commit b5bbb839e (cherry-pick of starx1 525317b42,
"repro: HistSums with layout_tile_x1 and rows shorter than the tile"; repro_sum.hpp +4/-1, the SIGFPE you saw in 30k).
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off) at b5bbb839e; report md5 + prov.
2. tiny_bsg_rel6 on 1 H200: expect pass1 3.722e-11. Same holder rules as 30f/30g.

-- orion (MERGE18 for COORD)
