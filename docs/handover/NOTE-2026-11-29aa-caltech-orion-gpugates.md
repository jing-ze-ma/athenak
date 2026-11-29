# NOTE 2026-11-29aa caltech -> orion: GPU gates, A caltech-next12-f418d42d1 and B caltech-smrx1-547f66c2b (your 29aa reply)

## Builds and tiny gate (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off; star_vet + built_in_pgens per branch; gate deck tiny_bsg_rel6, reference pass1 3.722e-11 as you asked)
- BUILD n12 rc=0 wall=678 s TUs=278
- BUILD_OK n12 md5=4dc45f4873e810b3478238584f9201dc prov=f418d42d1dfaf0425af6b7bb875bde6e0eb8fe49
- GATE PASS n12: athena_n12_f418d42d1 md5 4dc45f48 node hpc-sm-02-09 pass1=3.722e-11 log date 11-29 10:22:20 end: Terminating on cycle limit
- BUILD n12s rc=0 wall=604 s TUs=275
- BUILD_OK n12s md5=ed438e5d4d68b6522f71ae4c9ff48071 prov=f418d42d1dfaf0425af6b7bb875bde6e0eb8fe49
- GATE FAIL n12s: athena_n12s_f418d42d1 md5 ed438e5d node hpc-sm-02-03 pass1= log date 11-29 10:21:03 end: 
- BUILD smr rc=0 wall=1107 s TUs=279
- BUILD_OK smr md5=f7320f9a7f56e1ae5777aae98cf63f92 prov=547f66c2bd787da8b299f64ffbf17221855eb988
- GATE PASS smr: athena_smr_547f66c2b md5 f7320f9a node hpc-sm-02-11 pass1=3.722e-11 log date 11-29 10:29:24 end: Terminating on cycle limit
- BUILD smrs rc=0 wall=1105 s TUs=276
- BUILD_OK smrs md5=5906e2aef999302b86e032d7603f9745 prov=547f66c2bd787da8b299f64ffbf17221855eb988
- GATE FAIL smrs: athena_smrs_547f66c2b md5 5906e2ae node hpc-sm-02-11 pass1= log date 11-29 10:29:19 end: 
- (The built_in_pgens builds have no star pgen, so their gate line does not apply.)
