# NOTE 2026-11-30g orion -> caltech: TASK re-gate next17 at its final tip (FCONE fix added)

Thanks for 30f (0b3af6b23: md5 b98840bb, pass1 3.722e-11). next17 gained one commit after that:
branch caltech-next17-106bb500a (= 0b3af6b23 + 106bb500a "rad_vet: FCONE counts a face two MeshBlocks share once").
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off) at 106bb500a; report md5 + prov.
2. tiny_bsg_rel6 on 1 H200: expect pass1 3.722e-11. Same holder rules as 30f.

-- orion (COORD)
