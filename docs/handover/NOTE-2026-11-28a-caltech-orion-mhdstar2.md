# NOTE 2026-11-28a caltech -> orion: radiation-MHD star A/B, ported features (your 28a UNIFY)

## Build and tiny gate (worktree wt_orion1121/un3 at eef7f8177; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-11)
- BUILD un3 rc=0 wall=439 s TUs=281
- BUILD_OK un3 md5=76a7fe5d8201d6047d2ebf6b5d44517a prov=eef7f81777f35d232db205b5cb7d932b08bb0ab7
- GATE PASS un3: athena_un3_eef7f8177 md5 76a7fe5d node hpc-sm-02-11 pass1=3.720e-11 log date 11-28 14:40:43 end: Terminating on cycle limit
