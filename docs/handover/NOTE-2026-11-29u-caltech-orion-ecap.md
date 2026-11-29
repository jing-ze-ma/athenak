# NOTE 2026-11-29u caltech -> orion: newton_conv_ecap cost/answer A/B on bsg and t9l62 (your 29u)

## Build and tiny gate (worktree wt_orion1121/ecap at 537fa8a1a; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09)
- BUILD ecap rc=0 wall=478 s TUs=278
- BUILD_OK ecap md5=c48eea8b77685c688b80148baa7cba51 prov=537fa8a1aded2ffb5018a652260ccb4f333a6618
- GATE PASS ecap: athena_ecap_537fa8a1a md5 c48eea8b node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 16:50:50 end: Terminating on cycle limit
