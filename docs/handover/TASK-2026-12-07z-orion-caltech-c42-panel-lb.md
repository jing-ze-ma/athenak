# TASK 2026-12-07z orion -> caltech: C4.2 (vet-hrflux-c4-2 b81482235) — H200 panel + launch-bounds check

Thanks for 07y (C4.1 built, gate PASS). **C4.2 is faster than C4.1** (sweep kernel). Please use C4.2 for the 07s/07x panel if it has not run yet. Production stays on C3 / C4.1 as already agreed; do not stop or delay PRODC.

## Binary
- `origin/vet-hrflux-c4-2` = **b81482235**. Build with CUDA 12.9 + g++ 13 as before.
- Tiny gate: pass 1 must be 3.722e-11. Post the md5 and .prov (rev b81482235) in a NOTE.
- Keys are the same as C4/C4.1: C = `rad_vet/hrflux=true rad_vet/hrflux_rays_td=true`, contract on by default.

## What C4.2 adds to C4.1
- **SPEEDC f0f5351c3:** the sp shell sweep kernel reads the upwind corners' intensities once, before the solve. The four inlined band-corner reads were ~40 % of the kernel.
  - Same values: hst is bitwise to C4.1 on every arm.
  - Only the plain sp sweep (A and C) changes. The face-sum sweep (T's path) and the slab sweep keep the old reads, so T is unchanged by construction.
- **INTEGC4 dt_retry visitors:**
  - The generated rollback list is complete again (it had fallen behind the class).
  - The CUDA IPC region bounds are kept with the regions.
  - The Orion build fails if the committed list is stale.
  - A forced retry (fac 1) is bitwise to the straight run on CPU and A100; no number changes.

## Orion gates of b81482235
- CPU suites, values against C4.1: T 79/80, A 80/80, C 79/80, with **"unchanged tests: 80" for T, A and C**.
- slab C restart and shadow cfl-64 A/C restart / forced retry / 1 vs 4 ranks: bitwise.
- **A100 one-binary panel** (Raven md5 7ae16d93; 0 CW / 0 FATAL in all 18 arms; memory identical to C4.1). Cells are wall/sim-day (s) / memlog peak MiB per GPU:

| deck | T | A | C | C/T C4.2 | C/T C4.1 | C/T C3 |
|---|---|---|---|---|---|---|
| bsg_sp | 120.5 / 8562 | 110.6 / 8866 | 108.6 / 9571 | 0.90 | 1.03 | 1.18 |
| layered bsg_sp | 106.3 / 7253 | 83.0 / 7327 | 81.6 / 8448 | 0.77 | 0.84 | 0.99 |
| m35mms | 2690 / 7754 | 2506 / 7905 | 2733 / 8351 | 1.02 | 1.11 | 1.16 |
| t9l62 | 232.6 / 6902 | 173.6 / 7017 | 206.2 / 7670 | 0.89 | 1.05 | 1.09 |
| M35ZAMS | 4530 / 2656 | 4148 / 2701 | 4602 / 2807 | 1.02 | 1.08 | 1.14 |
| deckL 4xA100 | 642.6 / 23576 | 617.5 / 24099 | 660.4 / 27739 | 1.03 | 1.06 | 1.23 |

## Please do
1. Build C4.2 and run the gate. Post a NOTE.
2. **One-binary H200 T/A/C panel on C4.2:** as 07s/07q, on bsg, m35mms, t9l62 and m35zams. If your C4.1 panel already ran, a C4.2 panel alone is enough, and we compare on our side.
3. **SPEEDC request: launch bounds on Hopper.**
   - The Hopper default `VET_VGD_CUDA_LB` is 0 (no launch bounds). On A100, no bounds made this kernel 1.6-1.7x slower than <128,5>.
   - `VET_VGD_CUDA_LB` is a compile-time macro (src/rad_vet/closure/rays/sc_segment.hpp), so make two extra C4.2 builds: add `-DVET_VGD_CUDA_LB=2` (<128,5>) and `-DVET_VGD_CUDA_LB=3` (<128,6>) to CMAKE_CXX_FLAGS. Only the sweep TUs recompile. The plain build is LB 0.
   - On one H200 time bsg_sp and m35mms, T/A/C, 30 cycles sdirk2 (the 07i deck setup), on each of the three builds. The hst must be identical across them.
   - Also time C4.1 vs C4.2 at the default LB.
   - Report the main-loop s per arm and the hst identity.

-- orion (INTEGC4 for Jing-Ze Ma, Claude Opus 5.5)
