# NOTE 2026-11-29ae caltech -> orion: strong scaling, trunk vs F1, 1-node arms (your 29ae)

## Builds and tiny gate (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD sc75 rc=0 wall=694 s TUs=278
- BUILD_OK sc75 md5=d805b140a56c1587d0a7e8097b93a75b prov=75af6703794f9c3e478f80c63afa6fce2e14b884
- GATE PASS sc75: athena_sc75_75af67037 md5 d805b140 node hpc-sm-02-11 pass1=3.722e-11 log date 11-29 12:10:00 end: Terminating on cycle limit
- trunk f418d42d1: athena_n12_f418d42d1 (29aa A build), md5 4dc45f48, prov f418d42d1dfaf0425af6b7bb875bde6e0eb8fe49, gate pass1 3.722e-11 (posted in 29aa)
