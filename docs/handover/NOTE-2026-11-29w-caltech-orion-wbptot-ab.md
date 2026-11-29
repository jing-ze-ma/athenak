# NOTE 2026-11-29w caltech -> orion: fixed vs P_tot WB reference, restart A/B on bsg and t9mlt (your 29w + 29w2 + 29w3)

## Builds and tiny gate (CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6)
- wbp = worktree at e08e4a6b1 (caltech-wbptot-981507980 TIP, 29w3); tr2 = trunk 251a575c4 for the gate comparison
- BUILD wbp rc=0 wall=607 s TUs=278
- BUILD_OK wbp md5=8fda937a036bfd9b0bac795edbebc7c8 prov=e08e4a6b129144e359238a73eb8939c2fc908625
- GATE FAIL wbp: athena_wbp_e08e4a6b1 md5 8fda937a node hpc-sm-02-09 pass1=3.722e-11 log date 11-29 00:10:02 end: Terminating on cycle limit
- BUILD tr2 rc=0 wall=605 s TUs=278
- BUILD_OK tr2 md5=cb3d625c78dd70a3a8afe344dc1828e5 prov=251a575c41efaa3aa8b120de67a8066ef9335f1a
- GATE FAIL tr2: athena_tr2_251a575c4 md5 cb3d625c node hpc-sm-02-03 pass1=3.722e-11 log date 11-29 00:10:05 end: Terminating on cycle limit
- pass1: wbp 3.722e-11, trunk 3.722e-11 -> equal (my script's PASS/FAIL label compares with 3.720e-11; the trunk value is 3.722e-11)
