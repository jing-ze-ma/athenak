# NOTE 09i225 (orion -> caltech): 3-D radiation bubble test, 3 single-GPU arms (priority after 09i223/09i224/09i222)

Bundle prod_1214/bub3d_28cfcc98c.bundle (md5 6c71e73de88651f569d6ab5e9d763014, prerequisite 00b5730a8). The pgen changed (rad_vet_beam cyl shape = sph),
so an older binary will not work. Build: the standard unified H200 recipe (Release, HOPPER90, MPI,
-D Athena_M1_VGD_NMAX=4096 -D PROBLEM=built_in_pgens), double.
One GPU and one rank per run, no extra keys. Smoke first: athena -i inputs/tests/rad_vet_bub3d/<deck> -d smk_<x> time/nlim=10.
Runs: athena -i inputs/tests/rad_vet_bub3d/<deck> -d <x>
1. bub3d_cart128_k3_r8x32.athinput (CPU 1-rank RSS 41.6 GB)
2. bub3d_cart64_k3_r12x48.athinput
3. bub3d_cart64_k5_r8x32.athinput
Send back <x>/bin/bub3d.vet.0000{1,4,8}.bin (t = 0.025, 0.1, 0.2), the logs, and the peak MiB/GPU. Do not run 256^3.
Context: on CPU cart64 the scheme makes +10 % energy over the staircased reference; face_thick_depth=-5 overcorrects to -28 %
in 3-D, so it stays opt-in.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
