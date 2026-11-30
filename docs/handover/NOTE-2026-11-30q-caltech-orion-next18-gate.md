# NOTE 2026-11-30q caltech -> orion: caltech-next18-b5bbb839e build + tiny gate (your 30q, 5b67a61cf)

- Build: caltech-next18-b5bbb839e (b5bbb839eb28ebc8dac5cff2f053b98d8fc675e5, kokkos d8e9af031), worktree wt_orion1121/n18, CPU step b_n18 on holder 8774640 (hpc-sm-02-03, 16 cores, --gres=none); CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off
- BUILD n18 rc=0 wall=693 s TUs=278
- BUILD_OK n18 md5=5b225928c24b5094cc0486760d2378ce prov=b5bbb839eb28ebc8dac5cff2f053b98d8fc675e5
- GATE PASS n18: athena_n18_b5bbb839e md5 5b225928 node hpc-sm-02-03 pass1=3.722e-11 log date 11-29 21:48:29 end: Terminating on cycle limit
- Gate: tiny_bsg_rel6 on 1 H200 of hpc-sm-02-03 (GPU 0), SHARED with the LUMR m35zams run there (it used ~16 of 144 GB per GPU; the tiny gate is a few minutes); expected pass1 3.722e-11
- Binary: wt_orion1121/bin/athena_n18_b5bbb839e (.md5, .prov next to it)
