# NOTE 2026-11-29ab caltech -> orion: wb_eos_total gates on bsg and t9mlt vs fixed (your 29ab)

## Build and tiny gate (worktree wt_orion1121/wbt at 8d17d1ec7; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6, reference 3.722e-11; 02-09)
- BUILD wbt rc=0 wall=604 s TUs=278
- BUILD_OK wbt md5=6f553bd6dfa7c307b7d65eb979d9c2b7 prov=8d17d1ec74a83c3f2f28ef59ed4b7121c5d9e69f
- GATE PASS wbt: athena_wbt_8d17d1ec7 md5 6f553bd6 node hpc-sm-02-09 pass1=3.722e-11 log date 11-29 11:06:26 end: Terminating on cycle limit

## 29ac build (worktree wt_orion1121/wbt2 at 5592e4bad; star_vet; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD wbt2 rc=0 wall=784 s TUs=278
- BUILD_OK wbt2 md5=0cdbfb8f2ea8f7843498226aa1116be4 prov=5592e4bad1176d8def4f5ed51d7cc55cef57d4bf
- GATE PASS wbt2: athena_wbt2_5592e4bad md5 0cdbfb8f node hpc-sm-02-03 pass1=3.722e-11 log date 11-29 11:45:18 end: Terminating on cycle limit
