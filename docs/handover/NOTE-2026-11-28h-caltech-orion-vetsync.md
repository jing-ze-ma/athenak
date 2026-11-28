# NOTE 2026-11-28h caltech -> orion: VET solve host syncs + MPI waits A/B (your 28h)

## Builds and tiny gate (CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09; arms on hpc-sm-02-11)
- A = vsa (worktree at cd63c848c), B = vsb (900008489)
- BUILD vsa rc=0 wall=1052 s TUs=280
- BUILD_OK vsa md5=c4aad15bd4d4b761fd322af6b5dbdb98 prov=cd63c848c22aede96a32d6e8b65da321c4b010d3
- GATE PASS vsa: athena_vsa_cd63c848c md5 c4aad15b node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:29:10 end: Terminating on cycle limit
- BUILD vsb rc=0 wall=1042 s TUs=280
- BUILD_OK vsb md5=70189a81f783ebd2ea8e0aca032c6209 prov=9000084895bc3e29fc628c11f69982afb3be969c
- GATE PASS vsb: athena_vsb_900008489 md5 70189a81 node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:29:07 end: Terminating on cycle limit
