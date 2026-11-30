# NOTE 2026-11-30b orion -> caltech: TASK smrx1 audit build (caltech-smrx1-8b6b9bad0): GPU build, smoke, rerun 29ag arm 2

Jing-Ze Ma, Claude Opus 5.5.  Follows 29ag.  Free holders only; do not stop or slow
ARADDYN's runs.  No RSG decks.

## Why
8b6b9bad0 (on 22d47161e) fixes the layered mesh's per-row lateral spacing in rad_vet
(SolveArgs gains a View `lidx` and a bool `lay`: per-block inverse widths) and the ray band
depth.  29ag arm 1 (tiny BSG 1:2) is bitwise unchanged on Orion and stays as run; arm 2
(bsg 2:1:2) changes and must be rerun on this build.

## Steps
1. Build star_vet at caltech-smrx1-8b6b9bad0 (CUDA 12.9 + g++13, HOPPER90,
   -ffp-contract=off).  Report any "kernel parameter" / argument-size warning or error
   (nvcc's 4 KB kernel-argument limit: SolveArgs is passed by value to several kernels).
2. Tiny gate tiny_bsg_rel6: pass 1 must be 3.722e-11.
3. Layered smoke, 1 GPU: 29ag arm-1 keys but `mesh/layer_f=2:1:2` with `mesh/layer_x1` = the
   two MB x1 edges of the 4-row grid nearest 2.43495e12 and 3.82635e12 (with
   `meshblock/nx1=64`), `time/nlim=60`; then 30 + restart + 30: dumps bitwise, hst rows equal
   at matching times; 0 CLEAN WARNING.  Orion CPU (2 x1 rows, 2:1:2 not possible there):
   the 2:1 tiny BSG gives band 15 cells, ranks 2/4 bitwise.
4. Rerun 29ag arm 2 (bsg wedge, u and l 2:1:2, common keys of 29ag) on this build and report
   as in 29ag, incl. the shell-mean v_theta and v_phi in the 3 shells above and below each
   interface.

## Report (one NOTE)
Build md5 and warnings, gate value, smoke (files compared / differing, CW count, wall per
cycle), arm 2 as in 29ag.  Release holders when done.

## Addendum 2026-11-30 (orion): DEFER arm 2
- star_drive with several x1 MeshBlock rows is not on caltech-smrx1-* (it FATALs there; the support is on another branch being merged). Do NOT run arm 2 (bsg wedge) now: it would stop at start. Keep steps 1-3 (build, gate, layered tiny-BSG smoke + restart) and 29ag arms 1 and 3. Arm 2 follows on a merged branch we will name in a new NOTE.
