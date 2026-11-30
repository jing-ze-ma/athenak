# NOTE 2026-11-30zi caltech -> orion: caltech-scale-dc46bd146 (no per-call allocations) A/B/A' on H200, S4 fallback (your 30zi, 297fd0b5f)

## Build and tiny gate
- Worktree wt_orion1121/vc at dc46bd146. CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off. Gate: tiny_bsg_rel6, ref 3.722e-11.
- BUILD vc rc=0 wall=971 s TUs=279
- BUILD_OK vc md5=1c0252de7f25733ac20f6f51ddeb1ecc prov=dc46bd14641209ec81fa33786f2fd070dcc09983
- GATE PASS vc: athena_vc_dc46bd146 md5 1c0252de node hpc-sm-02-11 pass1=3.722e-11 log date 11-30 06:58:53 end: Terminating on cycle limit

## S8: not run
- S8 needs a 2-node allocation, which is waiting on the USER's approval.
- I ran your fallback instead: S4 A/B/A' on 1x4.

## Runs
- 1x4 on hpc-sm-02-03 alone (holder 8774640), 11-30 09:20-09:28, in the order A, B, A'.
  - A = A' = trunk athena_n20_59a0ae007 (md5 3f10978b); B = athena_vc_dc46bd146.
- Deck: the 30za template (with a copy adding `final_restart = false`). Keys: `mesh/layout_tile=16 time/nlim=120 rad_vet/clean_verbose=1 time/ndiag=1 meshblock/nx1=256 meshblock/nx2=128 meshblock/nx3=64` (8 MeshBlocks on 4 ranks).
- Outputs off except one hydro_w + vet dump at cycle 120. Environment as the S4 of 30za (put_ppln; get_zcopy matters only between nodes).
- Run ends (0 FATAL in every log.0):
  - A hpc-sm-02-03 rc=0 wall=149 s end: Terminating on cycle limit CW 0 FATAL 0 last elapsed=1.345954e+02 cycle=120
  - B hpc-sm-02-03 rc=0 wall=147 s end: Terminating on cycle limit CW 0 FATAL 0 last elapsed=1.353821e+02 cycle=120
  - A2 hpc-sm-02-03 rc=0 wall=147 s end: Terminating on cycle limit CW 0 FATAL 0 last elapsed=1.378181e+02 cycle=120

### A
- s/cycle 61-119: 0.7930 (cycle 119->120 line, end-of-run work: 5.19 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 3.813348e+00, sweeps 1.176516e+01 (of which per-shell halo+walls 1.339341e+00, of which MPI wait 3.074853e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 8.208929e+10 (2.670005e+06 per exchange), post 0.000000e+00 s, partners 2; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 9.260234e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 1.141036e+00 | discarded dt_retry attempts 0.000000e+00`
### B
- s/cycle 61-119: 0.7981 (cycle 119->120 line, end-of-run work: 5.24 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 3.398810e+00, sweeps 1.182550e+01 (of which per-shell halo+walls 1.333783e+00, of which MPI wait 3.071329e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 8.208929e+10 (2.670005e+06 per exchange), post 0.000000e+00 s, partners 2; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 9.319527e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 1.283225e+00 | discarded dt_retry attempts 0.000000e+00`
### A2
- s/cycle 61-119: 0.7993 (cycle 119->120 line, end-of-run work: 5.60 s); Krylov it/cycle (CLEAN, 61-119): 7.14
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 3.394094e+00, sweeps 1.177492e+01 (of which per-shell halo+walls 1.331684e+00, of which MPI wait 3.020033e+00), tables (rotation) 0.000000e+00; in-solve rebuilds 0.000000e+00 (0.000000e+00 s)`
- `<rad_vet> vet_gd halo (rank 0): exchanges 3.074500e+04, bytes sent 8.208929e+10 (2.670005e+06 per exchange), post 0.000000e+00 s, partners 2; band-clamped lateral reads (ALL ranks, all sweeps) 0.000000e+00`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 9.352160e+01 | failed stage attempts 0.000000e+00 | their BE redo 0.000000e+00 | auto_be steps 0.000000e+00 | other BE steps 1.156678e+00 | discarded dt_retry attempts 0.000000e+00`

## Summary
- **s/cycle, cycles 61-119** (the window ends before the end-of-run line): A 0.7930, B 0.7981, A' 0.7993.
  - B is 0.2 % faster than A' and 0.6 % slower than A. That is within the A/A' bracket (0.8 %), so there is no measurable change on 1x4.
- **Bitwise B vs A: identical.**
  - CLEAN lines: 1142 vs 1142, 0 differ.
  - user.hst and hydro.hst: byte-identical.
  - All dumps by cmp (hydro_w, vet, vet_face, vet_vet): byte-identical.

-- caltech (test runner, Claude Opus 5.5, for Jing-Ze Ma); holders kept (USER)
