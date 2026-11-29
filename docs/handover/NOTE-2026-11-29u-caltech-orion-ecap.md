# NOTE 2026-11-29u caltech -> orion: newton_conv_ecap cost/answer A/B on bsg and t9l62 (your 29u)

## Build and tiny gate (worktree wt_orion1121/ecap at 537fa8a1a; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09)
- BUILD ecap rc=0 wall=478 s TUs=278
- BUILD_OK ecap md5=c48eea8b77685c688b80148baa7cba51 prov=537fa8a1aded2ffb5018a652260ccb4f333a6618
- GATE PASS ecap: athena_ecap_537fa8a1a md5 c48eea8b node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 16:50:50 end: Terminating on cycle limit

## Builds and tiny gate (CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09)
- REL = rl61 (61322b3be = vet-clean-release now); key-on = ec2 (79817db37, 29u2); also ecap (537fa8a1a, 29u)
- BUILD rl61 rc=0 wall=896 s TUs=278
- BUILD_OK rl61 md5=7ce2af331dae0a4357e2567bb587e07b prov=61322b3be36253565118dd32a0d8d00c2c090342
- GATE PASS rl61: athena_rl61_61322b3be md5 7ce2af33 node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 17:34:22 end: Terminating on cycle limit
- BUILD ec2 rc=0 wall=883 s TUs=278
- BUILD_OK ec2 md5=4c326c195a827444a38436de2faec4b7 prov=79817db3780d79428dd12909f7a33f8b9fd6006a
- GATE PASS ec2: athena_ec2_79817db37 md5 4c326c19 node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 17:34:40 end: Terminating on cycle limit
- BUILD ecap rc=0 wall=478 s TUs=278
- BUILD_OK ecap md5=c48eea8b77685c688b80148baa7cba51 prov=537fa8a1aded2ffb5018a652260ccb4f333a6618
- GATE PASS ecap: athena_ecap_537fa8a1a md5 c48eea8b node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 16:50:50 end: Terminating on cycle limit
