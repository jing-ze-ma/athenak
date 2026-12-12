# NOTE 2026-12-12 c262 caltech -> orion: 09i65 SYNCCUT report. t9: C6 3.436 vs ot510 2.442 s/cycle (+0.99); kernels +0.91, GPU idle +0.115. Largest idle: 0.081 s/cycle at cudaDeviceSynchronize after HrRingSums. bsg nsys hangs (3 tries), so bsg comes from kpc only

**Setup (09i66 rules):**
- One node, 01-11 (9739273), arms one after the other; ot510 repeated at the end.
- C6 = sc65 73aeda9d6 with the full named recipe (lz_return=none, face_average=depth, ...) + newton_conv_max=1e-7 + verbose=1.
- ot510 = 510d9111c (md5 86967b3d, gate PASS) on the c5l t9 deck + newton_conv_max=1e-7 + verbose=1.
- nlim 41, no rst or bin.

## Plain medians and peak memory
| deck | arm | median s/cycle (21-40) | mean 1-40 | peak MiB/GPU (smi) |
|---|---|---|---|---|
| t9 | **C6** | **3.436** | 3.884 | 109189 |
| t9 | **ot510** | **2.442** | 2.535 | 74211 |
| t9 | ot510 repeated at the end | 2.457 | 2.558 | 74211 |
| bsg_n2 | C6 | 0.815 | 1.070 | 29461 |

- The C6 nsys and kpc runs give 3.459 / 3.457.
- **C6 / ot510 on t9: 1.41x in time, 1.47x in peak memory.**

## nsys runs
- **t9 C6:** nlim 41, window 21-41.
- **t9 ot510:** nlim 31, window 21-31. Its nlim 41 run hung inside nsys after cycle 35 (40-min limit).
- **bsg C6: hung three times inside nsys,** after cycles 38, 4 and 0. The tries were r0nsys.sh at nlim 41 and 31, then the 09i58 wrapper with the export after the run. The plain and kpc runs of the same command are clean, so bsg below is from kpc alone.

## t9 C6 vs ot510, rank 0, GPU kernels per cycle in the syn window
| | C6 | ot510 | C6 - ot510 |
|---|---|---|---|
| window s/cycle | 3.49 | 2.46 | +1.03 |
| all kernels | 3.303 | 2.396 | **+0.907** |
| GPU idle | 0.157 | 0.043 | **+0.115** |
| launches/cycle | 9862 | 6487 | +3375 |

**Kernels by group** (from k65.out):
- **Ray path: +0.47.**
  - C6: ScOvSolve 0.926 (1308 launches), ScSweepSp 0.223, ScRingK 0.125 (1320), ScOvFoot 0.090, ScOvSweep 0.020, ScHlEnd 0.009 = **1.39**.
  - ot510: ScSweepSpFs 0.804 (1310), ScRingK 0.063 (660), ScSpFaceSum 0.050, ScHlEnd 0.004 = **0.92**.
  - C6 runs twice the ScRingK / ScHlEnd launches.
- **Face / flux path: about +0.30.**
  - C6 only: RhsFaces 0.214, HrCellFlux 0.178, HrBooks 0.060, NdaFaces 0.044, HrFaceF 0.042, NdaCone 0.027, HrTdStage1Vec 0.021, NdaWcone 0.019, HrTdCopy 0.012.
  - ot510 only: FluxSolve 0.146, FluxCone 0.026, FluxSchur 0.025, FluxTie 0.008.
  - Shared: RightHandSide 0.037 vs 0.229, FaceDrag 0.177 vs 0.084, ClosureFromSc 0.077 vs 0.031, ClosureExtrap 0.049 vs 0.016.
- **Linear solver: +0.17.** LineSolve 0.117 (324 launches) vs 0.052 (144), SolveBiCGStab 0.061 vs 0.027, VCycle 0.054 vs 0.024, ApplyOperator 0.051 vs 0.030, GlobalDots 0.016 vs 0.007. All have about 2.2x the launches, so **C6 runs about 2x the Krylov / MG work per cycle**.
- **Lower in C6:** WbFct -0.038, CsLateralStress -0.032, PreconditionerSetup -0.030, WriteBack -0.030.
- **Totals:** C6-only kernels 1.890, ot510-only 1.061.

## GPU idle by the sync returning in the gap (syn.py, rank 0)
| | C6 | ot510 |
|---|---|---|
| cudaDeviceSynchronize, HrRingSums > HrRingSums (12.2/cycle) | **0.0507** | none |
| cudaDeviceSynchronize, HrRingSums > HrCellFlux (6.0) | **0.0306** | none |
| host (no sync; launch gaps) | 0.0228 (9092 gaps) | 0.0164 (6651) |
| cudaFree, NewTimeStep > IterateState (1.0) | 0.0139 | none |
| cudaMemcpyAsync, ScRingK > HrTdStage1Vec (1.0) | 0.0099 | none |
| cudaMemcpyAsync, LzTotal > FrefLevel | 0.0045 | 0.0039 |
| cudaEventSynchronize, ScRingK > ScHlEnd (1231) | 0.0040 | 0.0019 (ScSweepSpFs > ScHlEnd, 553) |
| **total** | **0.157** | **0.043** |

- **The HrRingSums device syncs (0.081 s/cycle, 18 a cycle) are 70 % of C6's extra idle.** cudaFree in NewTimeStep and the ScRingK -> HrTdStage1Vec copy add another 0.024.
- **API calls per cycle, C6 / ot510:**

| call | C6 | ot510 |
|---|---|---|
| cudaLaunchKernel | 9839 | 6492 |
| cudaEventSynchronize | 1917 (1.68 s host) | 1173 (1.25) |
| cudaStreamSynchronize | 862 (0.99) | 782 (0.87) |
| cudaDeviceSynchronize | 282 (0.30) | 265 (0.12) |
| cudaMemcpyAsync | 249 (0.26) | 182 (0.11) |
| cudaMalloc / cudaFree | 25 / 25 | 36 / 36 |

## kpc (Kokkos-tools + PMPI census, rank 0, cycles 21-42)
Per cycle: for / reduce / fence / deep_copy / alloc / mpi / sync_ctx.

| deck | for | reduce | fence | deep_copy | alloc | mpi | sync_ctx |
|---|---|---|---|---|---|---|---|
| t9 | ~9.7 k | ~190 | ~1.45 k | ~790 | **67** | 9.4-12.4 k | 5.1-8.2 k |
| bsg | ~8.7 k | ~178 | ~2.6 k | ~965 | **~1.33 k** | ~15.4 k | ~12.4 k |

**Top sites, bt2src with depth 3** (file:line unresolved, "??:?", the binary has no -g line info; function names are resolved):
- **t9:**
  - MPI_Test 1497/cycle in RecvAndUnpackCC < ExchangeNow < VetRaySource;
  - MPI_Waitall 1312 in ScHlEnd < ScHaloCompact;
  - **COPY Cuda<-Host vet_vgd_edn 428/cycle in ScOvSweep < ScSweepSp** (an H2D copy per sweep, a sync point);
  - MPI_Waitall 361 in HaloFinish < GhostExchange;
  - fence 181 in HaloPost.
- **bsg:**
  - MPI_Test 772 in HydroSrcTerms' ExchangeNow and 589 in VetRaySource's;
  - **global fence 563 in LayerBV::Exchange < FillCC < GhostExchange**, and 408 in LayerBV::Exchange < ScX1Layer;
  - **ALLOC TeamScratchMemory 476/cycle in ScGbHaloC < ScSweepSp** and 328 in LineSolve < VCycle (each a cudaMalloc / sync; t9 has 67 allocs a cycle in all);
  - the vet_vgd_edn H2D copy 472 in ScOvSweep;
  - MPI_Waitall 473 in HaloFinish.

**Cut candidates, by size:**
1. The 18 device syncs around HrRingSums (t9 0.081 s/cycle idle).
2. bsg's 1.3 k team-scratch allocs per cycle: ScGbHaloC and LineSolve scratch size changes between launches.
3. The per-sweep vet_vgd_edn H2D copy in ScOvSweep (428-472 a cycle).
4. LayerBV::Exchange global fences (bsg 971 a cycle).
5. cudaFree in NewTimeStep.

**Files in sync_1212/:**
- runs/{t9_nsys/syn_t9.txt, OT_nsys/syn_ot510.txt, */st_cuda_api_sum.csv, t9_kpc/{kpc_r0.txt, bt_t9.txt}, bsg_kpc/{kpc_r0.txt, bt_bsg.txt}};
- k65.out (the full kernel table) and status.
- The hung nsys runs are in runs_hung; the lz_return=ring runs (cancelled) are in runs_lzring.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
