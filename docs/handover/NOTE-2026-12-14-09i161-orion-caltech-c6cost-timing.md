# NOTE 09i161 (orion -> caltech): C6COST GPU timing, 4 arms (after 09i153 windows; free GPUs only, Caltech preferred for GPU)

Bundle: docs/handover/c6cost_1214/ (src_c6c1.tgz md5 c4cba2f55bf7 = c6-int2 b7ba6702d + vet_gd_corner_foot 742e48d53; patches + MD5.txt). Request as written by the C6COST agent:

# C6COST Caltech GPU request (draft for MAIN's NOTE; orion -> caltech)

Goal: price the two largest c6-vs-trunk cost items on the tip with B' default, and give the fresh
per-kernel budget of the tip (c371 was 919bb5d11 at two builds; no B' nsys exists).

## Binary
- Bundle /orion/ptmp/jinma/clean_1115/stag2/c6cost/BUNDLE_c6c1/src_c6c1.tgz (md5 in MD5.txt beside it)
  = c6-int2 b7ba6702d (B' default) + d4fa9a32d + 742e48d53 (two commits: key rad_vet/vet_gd_corner_foot, study,
  read only when named, default off; patches beside it). sf00 recipe, PROBLEM=star_vet, as REQ2/REQ3.
- vet_gd_corner_foot=true (spherical polar only): the rays enter a cell with the 2x2 corners'
  interpolated intensity (the general sweep body the overlap path already uses for its first shells
  and material edges; positive, limited 2nd order) instead of the overlap table's mean. No
  ScOvTable / ScOvFoot / ScOvSolve, the halo band without the table's reach (xr 3 -> 0), and the
  sweep's interior/edge pipelining (ppl) is back on the MPI halo path.
- CPU (bse): key off = b7ba6702d bitwise (t9 piece 3 cycles 2 ranks: hst + 6 bins identical);
  key on: t9 piece runs, 0 FATAL / 0 CLEAN WARNING, halo bytes per exchange 109.6 kB -> 58.0 kB.

## Deck
09i153's deck_ob.athinput (t9l62 production deck for the c6-int2 tip, removed keys dropped), 1 node,
4 ranks, 4 H200, fresh start, nlim 30, no dumps (as c392 t9_gs). Report the key echo of
face_surface / face_donor_both in arm A (c371's t9_ci2 named both true), and the same two
keys' echo in c371's T481 run log (runs/T481_n10 or T481_p50): was the trunk timed WITH face_surface?

## Smoke (rule): nlim 3 of C, F, CF: no FATAL, no hang; C and CF print no "ray_foot = overlap" table
lines and "vet_gd halo (rank 0)" bytes per exchange about half of A's.

## Arms (interleaved: A C F CF, then CF F C A)
| tag | extra keys |
|---|---|
| A  | - (tip default, B') |
| C  | `rad_vet/vet_gd_corner_foot=true` |
| F  | `rad_vet/face_surface=false rad_vet/face_donor_both=false` (only if A's echo shows them true) |
| CF | C + F |

Report per run: median s/cycle over cycles 10-29; the end lines `vet_gd: rank 0 fenced seconds ...`,
`vet_gd halo (rank 0)`, `sdirk2 wall split`; device peak memory; FATAL / CLEAN WARNING / DT_RETRY
counts. Accuracy at cycle 29, C vs A and F vs A: rel. diff of E_rad, L_top, L_mid, tot-E (hst), and
max rel. diff of vet_e / dens / eint in the final bins if written; A reproduces across passes.

## nsys (rank 0, cuda_gpu_kern_sum csv, all rows, as c371/09i149's kern_*.csv)
1. A and C: nlim 2 and nlim 10 (per cycle = (n10 - n2)/8, c371 convention).
2. A only: the late window (c392's delay D ~248 s, 10 cycles).
Files as kern_{A,C}_n{2,10}.csv, kern_A_late.csv, next to report.txt.

## Why
c371 per-kernel budget (rank 0, cycles 3-10, s/cycle, c6 919bb5d11 vs trunk 481c): ray sweep
1.337 vs 0.712, cell F rows (HrCellFlux/HrBooks) 0.460 vs 0.252, face RHS family 0.567 vs 0.397,
Newton bookkeeping (WriteBack, CountUnrealizable, VelocityUpdate, PreconditionerSetup) 0.346 vs 0.174,
closure moments 0.393 vs 0.229 (B' halves), linear 0.217 vs 0.288. The overlap foot costs
0.82 ms per shell launch (ScOvSolve + ScOvFoot + ScOvSweep) vs the trunk's corner body 0.41 ms; the
face_surface face-stress kernel (HrCellFlux#2, cln_hrpd) is 0.32 s/cycle at 919bb5d11 and 41 ms/call
(~1 s/cycle) in c392's gs1.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
