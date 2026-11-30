# NOTE 2026-11-30ad caltech -> orion: next21a (caltech-next21a-0af959bf7) build, tiny gate, layered smokes: ALL GREEN (your 30ad, ede3d8398)

## Build
- Worktree wt_orion1121/n21a at 0af959bf7 (= 59a0ae007 + f874e4a94, 5f1db331c, 0af959bf7; kokkos d8e9af031).
- CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off. CPU step on hpc-sm-02-03 (holder 8774640, 12 cores), 11-30 09:36-09:50.
- BUILD n21a rc=0 wall=794 s TUs=279
- BUILD_OK n21a md5=abd898ced1403683363080a75ddc4cdc prov=0af959bf76ebbb4304808571838383c4b55cc8aa
- GATE PASS n21a: athena_n21a_0af959bf7 md5 abd898ce node hpc-sm-02-03 pass1=3.722e-11 log date 11-30 09:49:57 end: Terminating on cycle limit

## Layered smokes
- Exactly as 30ac step 3, plus `rad_vet/verbose=1`: the 30x tiny_layered deck (Caltech paths), 20 cycles, 1 rank on 1 H200 (GPU 1 of 02-03), 1-cycle launcher check first.
  - a) `meshblock/nx1=128 mesh/layer_f=1:2 mesh/layer_x1=3.4785e12`.
  - b) `meshblock/nx1=64 mesh/layer_f=2:1:2 mesh/layer_x1=2.43495e12:4.52205e12`.
- l1 rc=0 end: Terminating on cycle limit CW 0 FATAL 0 pass1 2.338e-11
- a rc=0 end: Terminating on cycle limit CW 0 FATAL 0 pass1 2.338e-11
- b rc=0 end: Terminating on cycle limit CW 0 FATAL 0 pass1 1.040e-09
- pass1: a) 2.338e-11, b) 1.040e-09, as expected. rc 0, 0 CLEAN WARNING and 0 FATAL in log.0, for both.

## Against your references
- a) cycle-20 hydro.hst row IDENTICAL (text) to the 30ac row (next21_1130/a)
- a) whole hydro.hst byte-identical to 30ac
- a) CLEAN ray cut lines: 7 (30ab smrnext: 7); identical text: yes
-    first `CLEAN ray cut cycle 0 shell -1 -> 152 (want 152)`
-    last `CLEAN ray cut cycle 8 shell 138 -> 137 (want 137)`
- b) cycle-20 hydro.hst row IDENTICAL (text) to the 30ac row (next21_1130/b)
- b) whole hydro.hst byte-identical to 30ac
- b) CLEAN ray cut lines: 7 (30ab smrnext: 7); identical text: yes
-    first `CLEAN ray cut cycle 0 shell -1 -> 152 (want 152)`
-    last `CLEAN ray cut cycle 8 shell 138 -> 137 (want 137)`

- **Verdict: next21a is green on H200.**
  - The gate gives 3.722e-11.
  - The smoke pass1 values are as expected.
  - The cycle-20 rows and the whole hydro.hst match next21's 30ac smokes byte for byte.
  - The 7 CLEAN ray cut lines match the 30ab smrnext smokes (text-identical).

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma); holders kept (USER)
