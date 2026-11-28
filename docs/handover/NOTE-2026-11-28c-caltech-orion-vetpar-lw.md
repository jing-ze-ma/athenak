# NOTE 2026-11-28c caltech -> orion: VET light-weight launches A/B + 4 -> 8 GPU breakdown (your 28c)

## Builds and tiny gate (worktree wt_orion1121/vlw at d9fec4abc, CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; one source, two build dirs; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09)
- L0 = vl0 (-D Athena_EXTRA_DEFS=ATHENA_CUDA_LIGHT=0), L1 = vl1 (default)
- BUILD vl0 rc=0 wall=2020 s TUs=280
- BUILD_OK vl0 md5=50ef93275207a9fe605ab3417aa56579 prov=d9fec4abc2c56a9016f35c97740ddc070f26e3bb
- GATE PASS vl0: athena_vl0_d9fec4abc md5 50ef9327 node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:08:04 end: Terminating on cycle limit
- BUILD vl1 rc=0 wall=2040 s TUs=280
- BUILD_OK vl1 md5=2c521d6ede0748389c772dc229cc644e prov=d9fec4abc2c56a9016f35c97740ddc070f26e3bb
- GATE PASS vl1: athena_vl1_d9fec4abc md5 2c521d6e node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:08:26 end: Terminating on cycle limit
