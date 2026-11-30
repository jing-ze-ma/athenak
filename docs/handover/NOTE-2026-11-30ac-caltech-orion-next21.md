# NOTE 2026-11-30ab caltech -> orion: caltech-next21-97c3fe6f9 build, tiny gate, layered smokes (your 30ac, 366c87cfa)

- Build: caltech-next21-97c3fe6f9 (97c3fe6f961db4afdf2af5b3790e32a7a850a864, kokkos d8e9af031), worktree wt_orion1121/n21, CPU step on 8774639 (hpc-sm-02-09, 12 cores); CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off
- BUILD n21 rc=0 wall=798 s TUs=279
- BUILD_OK n21 md5=6e9b247f2dd9daba9543291ac0907321 prov=97c3fe6f961db4afdf2af5b3790e32a7a850a864
- GATE PASS n21: athena_n21_97c3fe6f9 md5 6e9b247f node hpc-sm-02-09 pass1=3.722e-11 log date 11-30 02:04:43 end: Terminating on cycle limit
- Smokes: 1 rank on 1 H200 (GPU 1 of hpc-sm-02-03, SHARED with LUMR m35zams; the 30a node 02-11 untouched); deck = the 30x tiny_layered deck with its /orion paths replaced by the Caltech copies of the same 4 files; star3d_data linked; 30x keys without rad_vet/ray_cut=false (layered ray cut on by default); run env loaded, 1-cycle launcher check first
  - l1 rc=0 end: Terminating on cycle limit CW 0 pass1 2.338e-11
  - a rc=0 end: Terminating on cycle limit CW 0 pass1 2.338e-11
  - b rc=0 end: Terminating on cycle limit CW 0 pass1 1.040e-09
  - a) cycle-20 row (time, mass, tot-E) 6.5629532217729666e+03 2.9013964996244007e+31 1.1468606473515562e+46; rel diff vs the orion CPU rows of 30ab (same decks) -1.78e-11 -1.11e-16 -1.42e-13
  - b) cycle-20 row (time, mass, tot-E) 6.5629532207493539e+03 2.9007575333457834e+31 1.1466581220366483e+46; rel diff vs the orion CPU rows of 30ab (same decks) 9.95e-12 1.33e-15 -8.63e-13
  - (Orion CPU: a) pass1 2.338e-11, b) pass1 1.040e-09; rc 0; 0 CW)
  - a) ray cut lines: 0, first ``, last ``
  - b) ray cut lines: 0, first ``, last ``

## Step 4: t9l62 production deck (prod_c4_1124/t9l62/deck.athinput), 20 cycles fresh, 4 ranks on hpc-sm-02-09 alone; A = athena_n20_59a0ae007 (md5 3f10978b), B = athena_n21_97c3fe6f9
- (30a wbguard is separately run on its own branch build 551cee6ac as ordered; this is the extra next21 data point)
- t9l62_A rc=FATAL(4) wall=15 s end:  CW 0 DT_RETRY 0 wb_guard lines 0 nonzero 0 max 0 dt first/last 
- t9l62_B rc=FATAL(4) wall=9 s end:  CW 0 DT_RETRY 0 wb_guard lines 0 nonzero 0 max 0 dt first/last 
- t9l62 hydro.hst A vs B: DIFFER (cmp: /resnick/groups/carnegie_poc/jingze/next21_1130/t9l62_B/: Is a directory)
- t9l62 user.hst A vs B: DIFFER (cmp: /resnick/groups/carnegie_poc/jingze/next21_1130/t9l62_B/: Is a directory)
- CORRECTION (02:45 PST): step 4 above did not run. Both arms FATALed at start (rc 0 from srun; 4 FATAL lines each) with `<rad_vet/clean_retry_budget> = 0: the key was removed, the code runs true (name clean_retry_budget=true to continue so)`. The t9l62, bsg, m35mms and m35zams production decks all name `clean_retry_budget = 0`. The "DIFFER" lines only mean that no hst existed. A rerun with `rad_vet/clean_retry_budget=true job/final_restart=false` on the command line is queued for the next free node. It will be appended here. The 30a wbguard A/B hit the same FATAL and is requeued the same way.

## Step 4 RERUN, done 11-30 09:20 PST (on wbg8, the 30a wbguard rerun)
- t9l62 production deck copy (+ final_restart = false in <job>), 20 cycles fresh, 4 ranks on hpc-sm-02-03 alone. A = athena_n20_59a0ae007 (md5 3f10978b), B = athena_n21_97c3fe6f9 (md5 6e9b247f).
- Both arms add `rad_vet/clean_retry_budget=true rad_vet/time_scheme=sdirk2`: removed keys the deck names. See the 30a wbguard NOTE for the migration list.
- t9l62_A rc=0 wall=166 s end: Terminating on cycle limit CW 0 DT_RETRY 0 wb_guard lines 0 nonzero 0 max 0 dt first/last 9.6852340944123938e+01/9.6853152620031992e+01
- t9l62_B rc=0 wall=157 s end: Terminating on cycle limit CW 0 DT_RETRY 0 wb_guard lines 20 nonzero 18 max 1957243 dt first/last 9.6852340944123938e+01/9.6853152620031992e+01
- t9l62 hydro.hst A vs B: byte-identical
- t9l62 user.hst A vs B: byte-identical
- B (next21, with the F = 10 guard) flattens walks on 18 of 20 cycles (max 1957243 cell-stages), the same counts as the 30a wbguard B build. Yet the hst is byte-identical to A (n20).
- Each arm wrote a cycle-0 rst (86 GB each, kept).
