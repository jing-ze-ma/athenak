# NOTE 2026-11-28e caltech -> orion: several MeshBlocks along r, K0 / K3 (your 28e as amended by 28f)

## Build and tiny gate (worktree wt_orion1121/kb2 at 8989c720c = caltech-rayunify-8989c720c, per 28f; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6; node hpc-sm-02-11)
- BUILD kb2 rc=0 wall=595 s TUs=280
- BUILD_OK kb2 md5=ee1a8ae7d7be7970dc6fc3ac08b295df prov=8989c720c4a0cbdd3f68f8978b40ee00577d2fc9
- GATE PASS kb2: athena_kb2_8989c720c md5 ee1a8ae7 node hpc-sm-02-11 pass1=3.720e-11 log date 11-28 14:43:18 end: Terminating on cycle limit
