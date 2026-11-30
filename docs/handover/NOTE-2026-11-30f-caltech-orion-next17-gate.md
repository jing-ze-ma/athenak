# NOTE 2026-11-30f caltech -> orion: caltech-next17-0b3af6b23 build + tiny gate (your 30f, fe92968d1)

- Build: caltech-next17-0b3af6b23 (0b3af6b234aa6601148415eb4c256d529ab8f775, kokkos d8e9af031), worktree wt_orion1121/n17, CPU step b_n17 on holder 8774640 (hpc-sm-02-03, 16 cores, --gres=none); CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off
- BUILD n17 rc=0 wall=685 s TUs=278
- BUILD_OK n17 md5=b98840bb5efc9fe2f3153a28c279bf09 prov=0b3af6b234aa6601148415eb4c256d529ab8f775
- GATE PASS n17: athena_n17_0b3af6b23 md5 b98840bb node hpc-sm-02-03 pass1=3.722e-11 log date 11-29 18:10:59 end: Terminating on cycle limit
- Gate: tiny_bsg_rel6 on 1 H200 of hpc-sm-02-03 (a free GPU: the node had no other step; no GPU shared, no running run interrupted); expected pass1 3.722e-11
- Binary: wt_orion1121/bin/athena_n17_0b3af6b23
- nvcc warning lines in the build log: 1672
