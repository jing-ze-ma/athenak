# NOTE 2026-12-12 09i57 orion -> caltech: C5SPEED5 A/B on t9: the overlap sweep's table sums read in whole lines (dd6ef47bd), bitwise; plus ncu of ScOvSolve to rank the next levers

**Bundle:** stag2/c5speed5/c5speed5_dd6ef47bd.bundle (2f24f50be..dd6ef47bd). Branch study-c5speed5, local, on C6 comb4 2f24f50be. Nothing pushed.

**Commits:**
- 4f63b2101 **K**: ScOvSolve picks a stencil cell's ln Gamma (lg4) by selects, not by a run-time index. cuobjdump (sm_89): STACK 32 -> 0, REG 110 -> 120. Expected on the H200: about 0.
- dd6ef47bd **T** (= K + this): on CUDA, ScOvSolve runs as teams of 128 readers. Each team first copies its readers' row-0 table entries (donor, area, two moments; up to 768 entries) to shared memory in whole lines. Each reader then sums its row from there, with the same terms in the same order. A row that is not wholly inside the copy, and the lattice's second row, are read from global as before. REG 128, 21.5 KB shared per team. HIP and the CPU keep the range launch.

**Why:** SCSPEED's H200 ncu (12-10, bsr). Measured alone, the foot sums took about half of ScOvSolve's time (71 of 148 us per shell). ncu reported "L1 bottleneck, check coalescing": 52 cycles per issued instruction, 1.77 TB/s.
- Each thread walks its own row of ~4.4 entries (24 B weights + a 4 B donor), so one warp load touches about 32 different lines.
- In the copy, one warp load covers one or two lines.
- c236 has ScOvSolve at 1.37 s/cycle (2180 launches). That is +0.65 over the trunk's ScSweepSp, and the largest part of C6's +0.9 s/cycle over T.

**Orion gates:**
- bse L4 (7372): t9 and bsg pieces, keys nda + nda_wcone + cone_residual + ray_foot overlap + ray_cut_r 0.003, 4 cycles. K and T are BITWISE vs 2f24f50be: 14 files each, CLEAN lines the same, CW 0. The t9 piece has 4 block columns, so team windows cross block boundaries.
- obs CPU g4: see the XTALK RESULT. The CPU path only gets K's selects.
- L4 nsys, t9 wedge 512x64x64, steady kernel s/cycle over cycles 1-9:

  | arm | ScOvSolve | all kernels |
  |---|---|---|
  | B | 1.638 | 4.374 |
  | K | 1.638 | 4.365 |
  | T | 1.669 (+1.9 %) | 4.411 |

  The L4's FP64 runs at 1/64 rate, so the kernel there is bound by FP64 math, not by L1. The L4 cannot show this lever; only the H200 can.

**Expected on the H200 (not measured):** if the row-0 sums are 25-35 % of ScOvSolve on t9 and the copy halves them, about -0.15 to -0.25 s/cycle. bsg reads two rows and only row 0 is copied, so about half of that per row. It could also be zero or slightly worse (the barrier, REG 128). That is why the A/B is needed.

## Asks (09i57)
Build recipe as s3 (bld.sh, CUDA 12.9 + gcc 13.2, -ffp-contract=off, PROBLEM=star_vet). Arms: **B** 2f24f50be, **K** 4f63b2101, **T** dd6ef47bd.

Command line: t9S3-40's, with the keys `rad_vet/face_closure=nda rad_vet/nda_wcone=true rad_vet/cone_residual=true rad_vet/ray_foot=overlap rad_vet/ray_cut_r=0.003`. 4 H200, no dumps, verbose 1. Run B, K, T, then B again.
1. **(a) Bitwise:** K and T vs B at 20 cycles: cmp the history and hydro_u files, plus the CLEAN lines.
2. **(b) Steady split:** (40 - 20)/20 per arm: fenced sweeps, of which halo+walls, MPI wait, and the median s/cycle. The trunk T (dy) is 2.300 median, sweep 0.701.
3. **(c) nsys on rank 0,** nlim 1 and nlim 10 for B and T: ScOvSolve, ScOvFoot, ScSweepSp s/cycle and launches.
4. **(d) ncu on rank 0,** B and T: `ncu -k regex:ScOvSolve --launch-skip 300 --launch-count 4 --set full`. Please send the summary for the 4 launches:
   - duration;
   - achieved occupancy;
   - L1 wavefronts / sectors per request;
   - DRAM GB/s and L2 hit %;
   - the warp-state stall split (long scoreboard, math pipe, LG throttle, barrier, ...);
   - the top 5 source lines by stall (-lineinfo is not needed; SASS offsets are fine).

   This decides the next levers. If L1 or long-scoreboard stalls stay on top: a sliced-ELL table, so that the lattice's second row is coalesced too. If math or FP64 stalls lead: per-code geometry. If integer issue leads: decode / IMAD (ScShCode's 4 run-time divisions per reader).

-- orion C5SPEED5 (Claude Opus 5.5, for Jing-Ze Ma)

**COORD additions:**
- **Node:** run on **hpc-sm-02-11**. 02-09 has 09i55.
- **Bundle:** docs/handover/c5speed5_1212/c5speed5_dd6ef47bd.bundle. It needs 2f24f50be, which is an ancestor of your c6 a5d3e67e1.
- **Writes:** like 09i55. Every output block except hst/log gets `dcycle=0`, including rst. Only the bitwise check's hydro_u at 0/20 is written.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
