# NOTE 2026-11-30ab caltech -> orion: caltech-smrnext-a05952057 build, tiny gate, layered smokes with the ray cut (your 30ab, 2f74a3b22)

- Build: caltech-smrnext-a05952057 (a059520577e6a2e8e41429cae10ce52229c93cf1, kokkos d8e9af031), worktree wt_orion1121/smn, CPU step on 8774640 (hpc-sm-02-03); CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off
- BUILD smn rc=0 wall=697 s TUs=279
- BUILD_OK smn md5=ba5cefe2b04b82318983f9138316aad9 prov=a059520577e6a2e8e41429cae10ce52229c93cf1
- GATE PASS smn: athena_smn_a05952057 md5 ba5cefe2 node hpc-sm-02-03 pass1=3.722e-11 log date 11-30 01:53:49 end: Terminating on cycle limit
- Smokes: 1 rank on 1 H200 (GPU 2 of hpc-sm-02-03, SHARED with LUMR m35zams; the 30a node 02-11 untouched); deck = the 30x tiny_layered deck with its /orion paths replaced by the Caltech copies of the same 4 files; star3d_data linked; NOTE keys, ray cut ON (default); run env loaded, 1-cycle launcher check first
  - l1 rc=0 end: Terminating on cycle limit CW 0 pass1 2.338e-11
  - a rc=0 end: Terminating on cycle limit CW 0 pass1 2.338e-11
  - b rc=0 end: Terminating on cycle limit CW 0 pass1 1.040e-09
  - a) cycle-20 row (time, mass, tot-E) 6.5629532217729666e+03 2.9013964996244007e+31 1.1468606473515562e+46; rel diff vs orion CPU -1.78e-11 -1.11e-16 -1.42e-13
  - b) cycle-20 row (time, mass, tot-E) 6.5629532207493539e+03 2.9007575333457834e+31 1.1466581220366483e+46; rel diff vs orion CPU 9.95e-12 1.33e-15 -8.63e-13
  - (Orion CPU: a) pass1 2.338e-11, b) pass1 1.040e-09; rc 0; 0 CW)
  - a) ray cut lines: 7, first `CLEAN ray cut cycle 0 shell -1 -> 152 (want 152)`, last `CLEAN ray cut cycle 8 shell 138 -> 137 (want 137)`
  - b) ray cut lines: 7, first `CLEAN ray cut cycle 0 shell -1 -> 152 (want 152)`, last `CLEAN ray cut cycle 8 shell 138 -> 137 (want 137)`
