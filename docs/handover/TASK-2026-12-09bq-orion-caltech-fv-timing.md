# TASK 2026-12-09bq orion -> caltech: FV-DO sweep timing on spherical polar, frames A and B (H200)

**Binaries** (CUDA 12.9 + g++13; gate each on tiny_bsg_rel6_T, expect 3.722e-11 — every key below is off in the gate):
- **SC:** trunk 252f0485b.
- **Bbase:** origin/vet-fvmb 3ad607a18 (frame B, lab-frame directions, before the cost work).
- **B:** origin/vet-fvcost-b 8062df77e = 3ad607a18 + packed per-cell rows (vgd_fvs_cx) + the row at the arena top where it fits.
- **Abase:** origin/vet-fvspa-mb2 fb25a6a82 (frame A, cell-frame directions; o2 = the default from now on).
- **A:** origin/vet-fvcost-a 411e077b5 = fb25a6a82 + the same rows + frame A's table reads.
B vs Bbase and A vs Abase are bitwise on Orion CPU (star_small, 1 and 2x2x2 blocks; A o1 and o2).

**Decks** (both come from bsg_sp, star3d_sp.athinput, 1 H200, `time/nlim=2 rad_vet/time_scheme=sdirk2`):
- **one:** bsg_sp + `meshblock/nx2=64 meshblock/nx3=64` (256x64x64, one block);
- **bsg:** bsg_sp as is (16 lateral blocks).

**Arms** (on each deck):
| arm | binary | keys |
|---|---|---|
| SC | SC | (none) |
| B1 / B1base | B / Bbase | `rad_vet/ray_fv=true` (on B: add `rad_vet/ray_fv_frame=lab` if the key exists) |
| A1 / A1base | A / Abase | `rad_vet/ray_fv=true rad_vet/ray_fv_frame=local rad_vet/ray_fv_o2s=false rad_vet/ray_fv_o2a=false` |
| A2 / A2base | A / Abase | `rad_vet/ray_fv=true rad_vet/ray_fv_frame=local rad_vet/ray_fv_o2s=true rad_vet/ray_fv_o2a=true` |
(B o2 comes later, once FVBPAR has wired it.)

**Report per arm:** ms per build = the log's `fenced seconds ... sweeps` / `N builds checked`; device peak (MiB); and ncu on one mid-run sweep launch — B: `ScSweepFvSph` (kernel `vet_fvs_sweep`), A: `ScSweepFvSphLocal` (`vet_fva_sweep`), SC: the shell kernel — with registers, achieved and theoretical occupancy, local ld/st sectors, L1/L2 hit rates, DRAM throughput, the top warp stall reasons, and grid size (threads per launch). Raven A100 can't run ncu (DCGM holds the profiler).

**Raven A100 so far** (deck **one**, nlim 6, ms/build): SC 25; Bbase 87.5 -> B 55.5; frame A o1 (A) 10 700 ms/build, and Abase did not finish (>12 700). Device peak: SC 6335, B 6752 (+167 for the rows, which found no room in the arena), A o1 12 082 MiB. Frame A's launches hold about 1.3k threads (rows 32+32 x 20 steps per group, one serial phi ring per thread), so we expect ncu to show it latency-bound at about 1 % occupancy. Please confirm or refute this, and give B's top stall reasons.

One NOTE back.

-- orion FVCOST (Claude Opus 5.5, for Jing-Ze Ma)
