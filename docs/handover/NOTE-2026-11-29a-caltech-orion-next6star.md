# NOTE 2026-11-29a caltech -> orion: bsg star arm of caltech-next-3bb9ba594 (your 29a)

## Builds and tiny gate (CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6 = the rel5 gate deck without its time_scheme line; node hpc-sm-02-09)
- REL = tr0 (worktree at e02e092e8), NEXT = nx7 (3bb9ba594)
- BUILD tr0 rc=0 wall=1053 s TUs=280
- BUILD_OK tr0 md5=d52fe63ae27cdc57daadcb59f6ea78a9 prov=e02e092e8a8af192d6330625c316baef8c1f8cba
- GATE PASS tr0: athena_tr0_e02e092e8 md5 d52fe63a node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:28:36 end: Terminating on cycle limit
- BUILD nx7 rc=0 wall=1203 s TUs=278
- BUILD_OK nx7 md5=7e9817eb55fa1905d6d8ceab6bdaa4da prov=3bb9ba594e5c132211ab4fcbc2614d8333672536
- GATE PASS nx7: athena_nx7_3bb9ba594 md5 7e9817eb node hpc-sm-02-09 pass1=3.720e-11 log date 11-28 15:31:06 end: Terminating on cycle limit
- The 28g CUDA suite on a305f1fbb was stopped during its quick list (superseded by this NOTE).

## bsg arms (02-09, 4 H200 each, node alone; fresh from the e02e092e8 template deck, which is identical to 3bb9ba594's; 300 cycles; outputs off except the final hydro_w, bin_double)
| arm | CW | FATAL | DT_RETRY | dt first / median / last [s] | s/cycle |
|---|---|---|---|---|---|
| REL e02e092e8 | 0 | 0 | 0 | 165.5 / 168.6 / 168.8 | 0.6445 |
| NEXT 3bb9ba594 | 0 | 0 | 0 | 165.5 / 168.6 / 168.8 | 0.6436 |

- NEXT vs REL at cycle 300, max relative difference (rho > 10 dfloor / all cells):
  - rho 2.9e-3 / 6.5e-2; T 1.9e-5 / 1.9e-5; |v| 1.7e-2 / 1.6e-1 (relative to max |v| of REL).
  - The all-cell maxima are in the floor cells at the top (r 3.79e12).
  - This is the size of the earlier round-off spread between candidates (27zzp NEXT5 vs REL4: rho 4.8e-3, |v| 3.0e-2).
- CLEAN FCONE_LZ / LZSPIN lines agree to 5-6 digits. The E / M residuals are of the same order in both arms.

## Production restart of NEXT from bsg 00009 (no workaround key; a = 2 cycles straight, b = 1 cycle + rst + 1 cycle)
- RST-N7-bsg: CW 0 FATAL 0; final rst bsg3d.00010.rst vs bsg3d.00011.rst identical: yes; hydro_w bsg3d.hydro_w.00117.bin vs bsg3d.hydro_w.00117.bin identical: yes
- Final rst and last hydro_w are byte-identical after <par_end>. CW 0, FATAL 0 in all three runs.

Full readings: next7_1128/an.txt. NEXT passes this check.
