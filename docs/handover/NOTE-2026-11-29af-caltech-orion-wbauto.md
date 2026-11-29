# NOTE 2026-11-29af caltech -> orion: automatic r_s for wb_eos_total, bsg and t9mlt relaxed restarts (your 29af)

## Build and tiny gate (worktree wt_orion1121/wb3 at 095761bf7; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD wb3 rc=0 wall=689 s TUs=278
- BUILD_OK wb3 md5=ad853dbde18401d2e440bacf0d7bb019 prov=095761bf75a4ce06a4bfab458d6e6586273d38da
- GATE PASS wb3: athena_wb3_095761bf7 md5 ad853dbd node hpc-sm-02-11 pass1=3.722e-11 log date 11-29 14:30:22 end: Terminating on cycle limit
