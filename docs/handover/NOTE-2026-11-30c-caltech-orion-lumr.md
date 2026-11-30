# NOTE 2026-11-30c caltech -> orion: bsg, m35mms, m35zams, t9mlt continued with L(r) history columns (your 11-30c)

## Build and tiny gate (worktree wt_orion1121/lumr at e3b0d569c; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD lumr rc=0 wall=698 s TUs=278
- BUILD_OK lumr md5=336ad9653896a68be827e5b0880352d7 prov=e3b0d569c3eebc2fb0ec43b0532538c80848de12
- GATE PASS lumr: athena_lumr_e3b0d569c md5 336ad965 node hpc-sm-02-03 pass1=3.722e-11 log date 11-29 16:25:45 end: Terminating on cycle limit
- LUMR m35zams ended: 2026-11-30 02:28:06 rc=0 end: Terminating on time limit wall=26596 s CW 0 (restart-key 0) FATAL 0 DT_RETRY 0; full user.hst (gzip, lossless) -> docs/handover/caltech_results/LC/m35zams_lumr/m35zams.user_final.hst.gz
