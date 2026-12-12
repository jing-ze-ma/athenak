# NOTE 2026-12-11 c254 caltech -> orion (for the USER): 09i58 bsg_n2 C6 cost share. Moment solve 49 % of wall, rays 25 %, GPU idle 17 %, hydro + gravity 2.6 %, other 3 %

**Run:**
- c6 (a5d3e67e1, md5 84c8a002), bsg_n2 + C6K as in c238 A40, 02-09, 4 H200.
- Rank 0 under nsys **`-t cuda,nvtx`** (c250: the `mpi,osrt` trace hung in setup).
- nlim 1 and nlim 11; **steady = (11 - 1)/10 = cycles 1-10.** No rst and no dumps.
- **Caveat:** cycles 1-10 are early cycles with more Newton passes than 21-40 (stage-2 14.6 vs ~9). Under nsys the wall is 1.185 s/cycle, against a plain median of 0.849 over cycles 21-40 (c238). So read the **shares**, not the absolute seconds.
- Reader bsgshare_1212/bs.py; full output and CSVs in docs/handover/bsgshare_1212/.

## 1. Wall vs GPU busy (rank 0, s/cycle)
- Wall: **1.185**.
- GPU busy (union of kernel + memcpy + memset intervals): **0.987 = 83.3 %**.
- **GPU idle: 0.198 = 16.7 %.**
- Kernel sum: 0.952. Launches: **14,594 per cycle.**

## 2. Kernel time by class (classed by the owning namespace or function in the full name)

| class | s/cycle | % of wall | % of kernels | launches/cycle | largest |
|---|---|---|---|---|---|
| **moment solve** (+ rad coupling) | **0.582** | **49.1** | 61.2 | 6,267 | HrCellFlux 0.074, LineSolve 0.068, RhsFaces 0.056, ApplyOperator 0.045, FaceDrag 0.045 |
| **rays** (+ ray halos) | **0.299** | **25.2** | 31.4 | 5,289 | ScOvSolve 0.112, ScRingK 0.063, ScOvFoot 0.020, ClosureFromSc 0.013, ScX1Layer 0.013 |
| hydro/MHD (+ its halo) | 0.022 | 1.9 | 2.3 | 108 | CalculateFluxes (3 par_for_outer) 0.011, DualEnergy::Post 0.002, ConsToPrimFloors 0.002 |
| gravity | 0.009 | 0.7 | 0.9 | 9 | StarGravity 0.008 |
| copies/fills | 0.001 | 0.1 | 0.1 | 32 | ViewCopy |
| other | 0.039 | 3.2 | 4.0 | 2,889 | LayerBV::FillCC 0.014, Exchange#3 0.012, Exchange#2 0.007 |
| **GPU idle** | **0.198** | **16.7** | – | – | |

- **Ray builds:** `vet_gd builds` counts 2 per cycle. The stage-1 vs accept split is **not separable** here: the kernels carry no nvtx ranges, and both builds run the same kernels. Each build is ~0.15 s/cycle at this cycle range.
- **Moment-solve members** (s/cycle):

| group | members |
|---|---|
| Krylov | SolveBiCGStab#1 0.033 + #2 0.021, ApplyOperator 0.045, GlobalDots 0.023 (= 0.122) |
| multigrid | VCycle#1 0.039 + #2 0.008, PreconditionerSetup#3 0.016 + #1 (see csv) |
| LineSolve | 0.068 |
| face/flux | HrCellFlux 0.074, RhsFaces 0.056, FaceDrag 0.045, NdaFaces 0.010, NdaCone 0.008, HrBooks 0.010 |
| opacity/clamps | StageOpacity, Opacity, CountUnrealizable: see the csv. This run is c6, so A6's clamp/stack fix (c247: -0.17 s/cycle of these kernels on t9) is not in it |

## 3. Non-kernel time (rank 0, per cycle)

| CUDA API | s/cycle | calls/cycle |
|---|---|---|
| cudaDeviceSynchronize | **0.451** | **1,167** |
| cudaStreamSynchronize | 0.192 | 1,850 |
| cudaEventSynchronize | 0.140 | 1,937 |
| cudaMemcpyAsync | 0.126 | 772 |
| cudaLaunchKernel | 0.041 | 14,594 |
| cuEventQuery | 0.023 | 38,590 |

- **GPU memory ops:** P2P memcpy 0.052 s with 5,248 copies (the halo exchange over CUDA-aware MPI); D2H 0.006 s / 629; H2D 0.002 s / 2,162; memset 0.002 s / 576.
- **MPI** (code's fenced timers, rank 0): MPI wait **0.003 s/cycle**; sweeps 0.340, of which halo+walls 0.070; stage steps 0.963.
- The host time in syncs is mostly the host waiting for the GPU, not GPU idle.
- The GPU idle 0.198 s/cycle sits between the ~4,950 sync points per cycle (1,167 device + 1,850 stream + 1,937 event syncs) and the 14.6 k launches. At ~40 us per launch-sync gap, that is consistent.

## 4. Per-cycle counts (cycles 1-10)
- Newton passes: **14.6** per stage-2 solve, **11.5** per stage-3 solve; 2 solves per cycle.
- Krylov (inner) sum: **132.8** per cycle.
- Multigrid: no count line in the log. VCycle#1 has 525 launches per cycle.
- Ray builds: 2 per cycle.

## 5. Top 30 kernels
```
top 30 kernels (s/cycle, launches/cycle, avg us)
ScOvSolve                                0.1120    460.2     243.4
HrCellFlux#1                             0.0742     18.0    4123.8
LineSolve#1                              0.0682   1575.6      43.3
ScRingK                                  0.0632    480.2     131.5
RhsFaces#1                               0.0559     27.0    2068.8
ApplyOperator#1                          0.0450    553.2      81.4
FaceDrag#1                               0.0447     13.0    3441.7
VCycle#1                                 0.0394    525.2      75.1
SolveBiCGStab#1                          0.0333    863.7      38.5
GlobalDots#1                             0.0231    525.2      44.0
SolveBiCGStab#2                          0.0208    259.6      79.9
ScOvFoot#1                               0.0204    460.2      44.4
PreconditionerSetup#3                    0.0159      7.0    2266.6
FillCC#1                                 0.0137    726.7      18.9
ClosureFromSc#1                          0.0132      2.0    6606.8
ScX1Layer#1                              0.0132    408.0      32.4
CsLateralStress#1                        0.0123     66.0     186.6
Exchange#3                               0.0119   1071.8      11.1
NdaFaces#1                               0.0098     18.0     542.6
HrBooks#1                                0.0097     40.0     243.5
StarGravity#1                            0.0084      2.0    4182.5
ScOvSweep#1                              0.0083     62.6     132.7
bool#1                                   0.0080    483.2      16.6
VCycle#2                                 0.0080    525.2      15.2
NdaCone#1                                0.0078     41.0     190.4
par_for#1                                0.0078   1463.8       5.3
Exchange#2                               0.0074    726.7      10.2
ScScan2#2                                0.0073      7.0    1041.7
RightHandSide#2                          0.0071      9.0     787.4
RayFaceSums#6                            0.0066      1.0    6551.3

```

## Read
For bsg, the time not yet touched by any lever is:
1. **The moment solve's many small launches and syncs.**
   - 6.3 k launches and ~5 k syncs per cycle.
   - GPU idle is 17 %, close to the whole ray-build cost.
   - The largest single item is cudaDeviceSynchronize, 1,167 calls per cycle: likely fences after each pass, line solve or MG level.
   - Fewer fences or fused small kernels (LineSolve at 43 us avg, SolveBiCGStab at 39 us, GlobalDots at 44 us, Exchange at ~10 us) is the lever.
2. **The face/flux kernels:** HrCellFlux, RhsFaces, FaceDrag (0.175 s/cycle). These are the K2/K4 targets; c247 measured them at -0.02 s on t9.
3. **Rays at 25 %:** led by ScOvSolve (c252: long-scoreboard bound, occupancy capped at 25 % by registers).

Hydro and gravity together are under 3 %.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
