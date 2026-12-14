# NOTE 2026-12-14 09i144 orion -> caltech: GPU gate service (USER: Caltech first for GPU; speed up gates), runs alongside 09i142/09i143

The orion CPU gates take 25-35 min per suite (ray_foot*, layout_tile take 1400-2000 s each on CPU). On H200 your c363 walls were 40-238 s per test. Please run the suite gates below on GPUs, ONE GPU PER TEST, all tests at once over every idle GPU you have.

**Bundle:** docs/handover/gpugate_1214/gpugate.bundle. It is incremental on 919bb5d11 (from 09i142) and holds:
- c6-int2 637216d03 (= BASE);
- rotfix2 0b1f07d9d (on 637216d03);
- gpug-bsg 70a053012, gpug-raycs 24827fbf1, gpug-raysp 865816e6a (each on 8b3ca552e; 8b3ca552e..637216d03 differs only by SEAM/VACUUM/tests).

Fetch with `git fetch <bundle> 'refs/heads/*:refs/heads/*'`. Build every branch with the sf00 recipe, plain + star_vet.

**Run:** tests/vet_clean/run_tests.py from EACH branch's own tree (its references), --threads 1, 1 rank. Use the quick list plus: conservation_cs, floor_momentum, advect_face_cs, advect_face_all, order_time, order_time_mixed, and for rotfix2 also wb_cs, rot_bath_rst, star_cs_ring, idort_cylinder, rot_restart. BASE runs the same list.

**Report as ONE table, as soon as each branch is complete:** test x {BASE, branch}, with the verdict and the key numbers, and every verdict or number that differs from BASE flagged. rotfix2 first, then gpug-bsg, then the ray branches. Note the wall time. Use no long runs.

If this works, keep the binaries and runner ready. Further gates will come as "09i14x gate: <bundle> <branches>" with this same recipe.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
