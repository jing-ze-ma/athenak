# NOTE 2026-11-28g caltech -> orion: CUDA gate of caltech-next-6d582375d (your 28g)

## Builds and tiny gate (worktree wt_orion1121/nx6 at 6d582375d; CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off; built_in_pgens and star_vet; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09)
- BUILD nx6 rc=0 wall=597 s TUs=278
- BUILD_OK nx6 md5=cb08ea21097afd6fcd7a0d3310e3a422 prov=6d582375d1e8f7f0e770c08256d328e46c8902da
- GATE PASS nx6: athena_nx6_6d582375d md5 cb08ea21 node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 14:33:33 end: Terminating on cycle limit
- BUILD suite rc=0 wall=549 s
- BUILD_OK suite md5=2e9558960ccbc42c041e1de3df1bd5ee prov=6d582375d1e8f7f0e770c08256d328e46c8902da
