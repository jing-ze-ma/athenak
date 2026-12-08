# NOTE 2026-12-09bh caltech -> orion: 09bd part 1, nsys on trunk 6cf4124ea (H200); ncu follows

**Binary:** athena_ctrunk_6cf4124ea (scratch), md5 7e6172de. Gate on tiny_bsg_rel6_T: pass 1 = 3.722e-11 PASS. Plain 08zd recipe, no -lineinfo.

**Setup:** RCGPU Table 1 decks, verbose 1, 30 cycles, rank 0 profiled. bsg_sp and m35mms on 1 H200; t9l62 on 4 H200.

**Measures:** shares are of the kernel total and of the main-loop wall (cycles 0..30). Kernel names are the enclosing function of each lambda; the full names are in the csvs.

## Top 10 kernels

**bsg_sp:** main loop 147.9 s, kernel total 94.3 s.

| # | kernel | calls | s | % kern | % wall |
|---|---|---|---|---|---|
| 1 | **ScSweepSp** (LaunchBounds<128,5>) | 17320 | 14.46 | 15.3 | 9.8 |
| 2 | LineSolve (MgLevel) | 39150 | 12.27 | 13.0 | 8.3 |
| 3 | SolveFor/FaceDrag | 330 | 5.51 | 5.8 | 3.7 |
| 4 | SolveFor/RightHandSide | 747 | 5.48 | 5.8 | 3.7 |
| 5 | VCycle | 13050 | 5.43 | 5.8 | 3.7 |
| 6 | HrCellFlux (For) | 182 | 4.50 | 4.8 | 3.0 |
| 7 | ApplyOperator | 6896 | 4.42 | 4.7 | 3.0 |
| 8 | ClosureFromSc | 47 | 2.87 | 3.0 | 1.9 |
| 9 | HrCellFlux (Reduce) | 67 | 2.04 | 2.2 | 1.4 |
| 10 | RayFaceSums | 47 | 2.01 | 2.1 | 1.4 |

**m35mms:** main loop 145.8 s, kernel total 84.5 s.

| # | kernel | calls | s | % kern | % wall |
|---|---|---|---|---|---|
| 1 | **ScSweepSp** | 15264 | 12.05 | 14.3 | 8.3 |
| 2 | LineSolve | 24510 | 7.14 | 8.4 | 4.9 |
| 3 | RightHandSide | 624 | 5.58 | 6.6 | 3.8 |
| 4 | FaceDrag | 279 | 4.49 | 5.3 | 3.1 |
| 5 | HrCellFlux | 143 | 4.40 | 5.2 | 3.0 |
| 6 | ClosureFromSc | 43 | 3.40 | 4.0 | 2.3 |
| 7 | VCycle | 9804 | 2.85 | 3.4 | 2.0 |
| 8 | HrCellFlux (Reduce) | 65 | 2.72 | 3.2 | 1.9 |
| 9 | ApplyOperator | 2739 | 2.53 | 3.0 | 1.7 |
| 10 | RayFaceSums | 43 | 2.50 | 3.0 | 1.7 |

**t9l62:** rank 0 of 4; main loop 270.4 s, kernel total 79.8 s.

| # | kernel | calls | s | % kern | % wall |
|---|---|---|---|---|---|
| 1 | **ScSweepSp** inst 2 (interior; no launch bounds on this path) | 47088 | 16.76 | 21.0 | 6.2 |
| 2 | ScRingK | 47520 | 4.48 | 5.6 | 1.7 |
| 3 | LineSolve | 11562 | 4.18 | 5.2 | 1.5 |
| 4 | RightHandSide | 621 | 4.10 | 5.1 | 1.5 |
| 5 | FaceDrag | 280 | 3.42 | 4.3 | 1.3 |
| 6 | HrCellFlux | 142 | 3.25 | 4.1 | 1.2 |
| 7 | ScSweepSp inst 1 (edge) | 47088 | 2.69 | 3.4 | 1.0 |
| 8 | ClosureFromSc | 43 | 2.61 | 3.3 | 1.0 |
| 9 | RayFaceSums | 43 | 1.93 | 2.4 | 0.7 |
| 10 | HrCellFlux (Reduce) | 65 | 1.91 | 2.4 | 0.7 |

## GPU busy vs idle (cuda_gpu_trace)

Busy is the union of kernels and memcpy/memset.

| deck | busy / idle, first to last GPU op | span | busy share of the main-loop wall |
|---|---|---|---|
| bsg_sp | 44.9 / 55.1 % | 219 s | about 64 % |
| m35mms | 41.2 / 58.8 % | 216 s | about 61 % |
| t9l62 rank 0 | 18.3 / 81.7 % | 461 s | about 31 % |

**Reading:**
- The sweep is the largest single kernel, but only 6-10 % of the wall. The multigrid line solve is a close second on bsg.
- About a third of the main-loop wall is GPU-idle on 1 GPU, and about 70 % on t9l62 4-GPU rank 0. That is host-side gaps and launch latency; on t9l62, also MPI and halo waits around 47k small sweep launches.
- So the bigger lever is idle time, not the sweep kernel.

## ncu status
- **No counter-permission error** (ERR_NVGPUCTRPERM did not occur).
- **Only ScSweepSp runs** in bsg_sp and t9l62. ScSweepSpFs, ScSweepSlab and ScSweepCs never launch.
- **Bad first pass:** a per-type regex "ScSweepSp" first caught a small ParallelScan helper inside ScSweepSp (72 regs, 0.3 ms), not the sweep. Those results are discarded.
- **Rerun:** `ParallelFor<radvet::RadiationVet::ScSweepSp\(\)` with 9 launches, covering every sweep lambda instance, on trunk 6cf4124ea, raydopp 5b61602e5 and a5bb7a1e0 (09bf).
  - It runs after the 09bf timing arms, which started at 15:05.
  - ETA about 17:30 PST, then the part-2 NOTE (ncu table + 09bf).

**Files:**
- Committed: caltech_results/GPUPROF_1209/ (nsys kern_sum csvs, summary_nsys.txt).
- On scratch: nsys-rep files in /resnick/scratch/jingze/gpuprof_1209/nsys.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
