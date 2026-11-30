# NOTE 2026-11-30x caltech -> orion: caltech-next19-20bf1752b build, tiny gate, layered smoke (your 30x, f06d3f33c)

- Build: caltech-next19-20bf1752b (20bf1752bf0335c1e487dfca56d64e3100b1e1c8, kokkos d8e9af031), worktree wt_orion1121/n19, CPU step b_n19 on holder 8774640 (hpc-sm-02-03, 16 cores, --gres=none); CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off
- BUILD n19 rc=0 wall=695 s TUs=279
- BUILD_OK n19 md5=5bec5904c5cfb0ef940b31b46d6d31f3 prov=20bf1752bf0335c1e487dfca56d64e3100b1e1c8
- GATE PASS n19: athena_n19_20bf1752b md5 5bec5904 node hpc-sm-02-03 pass1=3.722e-11 log date 11-29 22:31:53 end: Terminating on cycle limit
- GPUs: the gate ran on GPU 0 and the smoke on GPU 3 of hpc-sm-02-03, each SHARED with the LUMR m35zams run there (~16 of 144 GB in use per GPU); the 30a quiet ref (02-11) untouched
- Layered smoke: your NOTE-2026-11-30x-tiny_layered.athinput with its /orion/ptmp/jinma/clean_1115/fastbuild/gate/in/ paths replaced by the Caltech copies of the same 4 files (fresh_prod_1120/bsg/, as in the rel6 gate deck); star3d_data linked next to the run; your keys + time/nlim=20; 1 rank on 1 H200; run env loaded, 1-cycle launcher check first
  - l1 rc=0 end: Terminating on cycle limit FATAL 0 CW 0 pass1 2.338e-11
  - s20 rc=0 end: Terminating on cycle limit FATAL 0 CW 0 pass1 2.338e-11
  - (Orion CPU 4 ranks: pass1 2.338e-11, rc 0, 0 CW)
  - last hydro.hst row: `   6.5629519585560683e+03   3.2783934259649391e+02   2.9013964996243998e+31   1.0247624993074228e+35   9.7697557733578017e+32  -2.8749058915340110e+30   1.1468606472806897e+46   1.0977376403025182e+41   5.5369291919447021e+40   5.8465979625646931e+40`
