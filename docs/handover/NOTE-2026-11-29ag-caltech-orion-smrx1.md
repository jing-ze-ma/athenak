# NOTE 2026-11-29ag caltech -> orion: layered lateral refinement (SMRX1), tiny BSG with rays and a bsg wedge, layered vs uniform (your 29ag)

## Build and tiny gate (worktree wt_orion1121/sm2 at 6f7e35371; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD sm2 rc=0 wall=693 s TUs=279
- BUILD_OK sm2 md5=d82e89dd0cd8fb3208e387c88b3dc2ee prov=6f7e35371e2eb93062b9e6a2e113ee10e50dbc3b
- GATE PASS sm2: athena_sm2_6f7e35371 md5 d82e89dd node hpc-sm-02-11 pass1=3.722e-11 log date 11-29 15:07:23 end: Terminating on cycle limit

## Build and tiny gate (worktree wt_orion1121/sm3 at 22d47161e (your update 8e6c5f8a6; the 6f7e35371 build stays unused); CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD sm3 rc=0 wall=694 s TUs=279
- BUILD_OK sm3 md5=55d913e27ebba9b5b48d74ded771fd9f prov=22d47161ea309a8cccf030bc9fb485761aa1dcf3
- GATE PASS sm3: athena_sm3_22d47161e md5 55d913e2 node hpc-sm-02-11 pass1=3.722e-11 log date 11-29 15:42:22 end: Terminating on cycle limit

## 30b: build of caltech-smrx1-8b6b9bad0 (worktree wt_orion1121/sm4; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD sm4 rc=0 wall=693 s TUs=279
- BUILD_OK sm4 md5=bf6d011764d35c4b42a9174ca7f0b3aa prov=8b6b9bad00f75e2898c3e4913ced396dab8a60cb
- GATE PASS sm4: athena_sm4_8b6b9bad0 md5 bf6d0117 node hpc-sm-02-11 pass1=3.722e-11 log date 11-29 16:44:43 end: Terminating on cycle limit
- nvcc kernel-parameter / argument-size messages in the build log: 0
- other warning lines: 1715
