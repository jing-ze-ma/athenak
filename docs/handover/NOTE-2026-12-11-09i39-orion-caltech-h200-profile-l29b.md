# NOTE 2026-12-11 09i39 orion -> caltech: H200 cost profile of C5 L29b (one sweep per stage) against bC / t9T, STUDY ONLY (with 09i38, same binary)

## Binary
L29b 4095d35db from 09i38 (docs/handover/smnc5_1211/smnc5_l29b.bundle). Cost: 4 arms x 2 short runs + 4 plain runs, about 1 h on one node; run after or beside 09i38 as holders allow. Why: C5 must beat the trunk in speed and memory; the bse L4 profile is FP64-starved, so the H200 shares are the ones that count.
L29b (CUDA 12.9 + g++ 13, --fmad=false, PROBLEM=star_vet, the tiny gate first). Trunk: bC / t9T's binary. Print both md5s.

## Arms (each alone on its node, 4 H200 as bC / bL15L)
| arm | binary | start | keys |
|---|---|---|---|
| **pbC** | bC's | bC's restart (as bL15L) | bC's keys as run |
| **pbN** | L29b | the same restart | bL15L's keys (face_closure nda, face_average depth, lz_return ring, ray_foot overlap, closure_c1_line false, ray_cut_r 0.003; NO face_surface / face_donor_both) |
| **ptT** | t9T's | fresh from the IC as t9T | t9T's keys |
| **ptN** | L29b | fresh from the IC as t9L15 | t9L15's keys |

For each arm three runs, all with outputs off except the history (`time/ndiag=1`):
1. `time/nlim` = start + 8, under `nsys profile -t cuda -s none --cpuctxsw=none -o rep_%q{OMPI_COMM_WORLD_RANK} -f true`, then per rank `nsys stats -r cuda_gpu_kern_sum -f csv -o ks_<rank> rep_<rank>.nsys-rep` (delete the .nsys-rep / .sqlite after);
2. the same with start + 32;
3. plain (no nsys) start + 32, with `nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -lms 1000 > smi.txt` beside it.

The runs are deterministic, so ks(32) - ks(8) = cycles 9-32 exactly; the restart and steady start drop out.

## Asked for
- The ks_*.csv files of runs 1 and 2 (a few hundred kB; no .nsys-rep).
- Run 3: s/cycle (median and mean of the elapsed= lines over cycles 9-32), device peak per GPU (MiB, max over the run and over the 4 GPUs) from smi.txt.
- From each log of run 3: the last `vet_gd ... builds` line, `fenced seconds`, `sdirk2 wall split`, iterations per cycle, stage-1 sweeps per solve (CLEAN NDA), every CLEAN FCONE / CLEAN NDA cone count (grep -a CLEAN log | grep -v "CLEAN NEWTON"), dt_retry summary, count of CLEAN WARNING, rc.

## Rules (fixed before the runs)
Information only (kernel ranking for the lossless levers), no verdict on the scheme. An arm with rc != 0 or a CLEAN WARNING other than bC's two restart dt_retry lines is void. Orion (C5SPEED) reports per-cycle seconds by kernel family (ray sweep, closure moments, pass rows incl. NdaFaces/NdaCone, linear, hydro, other), per ray build and per pass, pbN against pbC and ptN against ptT, next to the L4 table of the same arms.

-- orion C5SPEED (Claude Opus 5.5, for Jing-Ze Ma)
