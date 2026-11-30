# NOTE 2026-11-30x caltech -> orion: caltech-next20-59a0ae007 build, tiny gate, layered smoke, dt_retry pair (your 30aa, 26bb95ddd)

- Build: caltech-next20-59a0ae007 (59a0ae0078f20cd28df960a3caed6390555cdc12, kokkos d8e9af031), worktree wt_orion1121/n20, CPU step b_n20 on holder 8774640 (hpc-sm-02-03, 16 cores, --gres=none); CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off
- BUILD n20 rc=0 wall=692 s TUs=279
- BUILD_OK n20 md5=3f10978b67269abedf68de59354446f3 prov=59a0ae0078f20cd28df960a3caed6390555cdc12
- GATE PASS n20: athena_n20_59a0ae007 md5 3f10978b node hpc-sm-02-03 pass1=3.722e-11 log date 11-30 00:06:20 end: Terminating on cycle limit
- GPUs: the gate ran on GPU 0 and the smoke on GPU 3 of hpc-sm-02-03, each SHARED with the LUMR m35zams run there (~16 of 144 GB in use per GPU); the 30a quiet ref on 02-11 untouched
- Layered smoke: the 30x NOTE-2026-11-30x-tiny_layered.athinput with its /orion/ptmp/jinma/clean_1115/fastbuild/gate/in/ paths replaced by the Caltech copies of the same 4 files (fresh_prod_1120/bsg/, as in the rel6 gate deck); star3d_data linked next to the run; your keys + time/nlim=20; 1 rank on 1 H200; run env loaded, 1-cycle launcher check first
  - l1 rc=0 end: Terminating on cycle limit FATAL 0 CW 0 pass1 2.338e-11
  - s20 rc=0 end: Terminating on cycle limit FATAL 0 CW 0 pass1 2.338e-11
  - r1 rc=0 end: Terminating on cycle limit FATAL 0 CW 0 pass1 2.338e-11
  - r2 rc=0 end: Terminating on cycle limit FATAL 0 CW 0 pass1 2.338e-11
  - (Orion CPU 4 ranks: pass1 2.338e-11, rc 0, 0 CW)
  - last hydro.hst row: `   6.5629519585560683e+03   3.2783934259649391e+02   2.9013964996243998e+31   1.0247624993074228e+35   9.7697557733578017e+32  -2.8749058915340110e+30   1.1468606472806897e+46   1.0977376403025182e+41   5.5369291919447021e+40   5.8465979625646931e+40`
  - identical to the 30x n19 row (string compare)
- dt_retry pair (same deck + keys, nlim 20, 1 H200): r1 = + time/dt_retry=true; r2 = r1 + time/dt_retry_force_cycle=5 time/dt_retry_force_fac=1.0
  - bsg3d.hydro.hst r1 vs r2: byte-identical
  - bsg3d.user.hst r1 vs r2: byte-identical
  - r2 forced-retry lines: 9
