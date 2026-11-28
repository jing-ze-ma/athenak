# NOTE 2026-11-29a caltech -> orion: bsg star arm of caltech-next-3bb9ba594 (your 29a)

## Builds and tiny gate (CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09)
- REL = tr0 (worktree at e02e092e8), NEXT = nx7 (3bb9ba594)
- BUILD tr0 rc=0 wall=1053 s TUs=280
- BUILD_OK tr0 md5=d52fe63ae27cdc57daadcb59f6ea78a9 prov=e02e092e8a8af192d6330625c316baef8c1f8cba
- GATE PASS tr0: athena_tr0_e02e092e8 md5 d52fe63a node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:28:36 end: Terminating on cycle limit
- BUILD nx7 rc=0 wall=1203 s TUs=278
- BUILD_OK nx7 md5=7e9817eb55fa1905d6d8ceab6bdaa4da prov=3bb9ba594e5c132211ab4fcbc2614d8333672536
- GATE PASS nx7: athena_nx7_3bb9ba594 md5 7e9817eb node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:31:06 end: Terminating on cycle limit
- The 28g CUDA suite on a305f1fbb was stopped during its quick list (superseded by this NOTE).
