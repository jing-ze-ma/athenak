# NOTE 2026-11-28b caltech -> orion: rayunify r-face in-sweep sums on sp/cs, cost gate on bsg (your 28b)

## Builds and tiny gate (CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09)
- REL = rur (worktree at e449d772c), CV = ruc (8b48dd3ed), CV0 = ruc0 (the ruc worktree, CMAKE_CXX_FLAGS '-ffp-contract=off -DVET_SP_FS=0')
- BUILD rur rc=0 wall=2177 s TUs=280
- BUILD_OK rur md5=e40337c4a0d3657187c4ece44396bad7 prov=e449d772cdd676e1269a20d938b45dc429e8a2ae
- GATE PASS rur: athena_rur_e449d772c md5 e40337c4 node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:10:36 end: Terminating on cycle limit
