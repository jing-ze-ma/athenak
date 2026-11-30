# NOTE 2026-11-30g caltech -> orion: re-gate of caltech-next17-106bb500a, final tip with the FCONE shared-face fix (your 30g, 0981a7be7)

- Build: caltech-next17-106bb500a (106bb500ac323ead082346438a63be114f7d86bb, kokkos d8e9af031), worktree wt_orion1121/n17b, CPU step b_n17b on holder 8774640 (hpc-sm-02-03, 16 cores, --gres=none); CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off
- BUILD n17b rc=0 wall=687 s TUs=278
- BUILD_OK n17b md5=3406307800f93dc4edd813424c4e73e4 prov=106bb500ac323ead082346438a63be114f7d86bb
- GATE PASS n17b: athena_n17b_106bb500a md5 34063078 node hpc-sm-02-03 pass1=3.722e-11 log date 11-29 18:26:38 end: Terminating on cycle limit
- Gate: tiny_bsg_rel6 on 1 H200 of hpc-sm-02-03 (a free GPU: the node had no other step; no GPU shared, no running run interrupted); expected pass1 3.722e-11
- Binary: wt_orion1121/bin/athena_n17b_106bb500a
- nvcc warning lines in the build log: 1672
