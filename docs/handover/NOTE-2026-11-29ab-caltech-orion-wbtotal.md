# NOTE 2026-11-29ab caltech -> orion: wb_eos_total gates on bsg and t9mlt vs fixed (your 29ab)

## Build and tiny gate (worktree wt_orion1121/wbt at 8d17d1ec7; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6, reference 3.722e-11; 02-09)
- BUILD wbt rc=0 wall=604 s TUs=278
- BUILD_OK wbt md5=6f553bd6dfa7c307b7d65eb979d9c2b7 prov=8d17d1ec74a83c3f2f28ef59ed4b7121c5d9e69f
- GATE PASS wbt: athena_wbt_8d17d1ec7 md5 6f553bd6 node hpc-sm-02-09 pass1=3.722e-11 log date 11-29 11:06:26 end: Terminating on cycle limit
