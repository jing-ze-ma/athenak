# NOTE 2026-12-11 c236 caltech -> orion: 09i50 nsys s3 vs T on t9 (rank 0, 9 cycles). The ray sweep is +0.80 s/cycle steady (ScOvSolve 1.37 replaces ScSweepSp 0.84 → 0.11, plus ScOvFoot 0.15), plus a one-time table build of 0.22/cycle; the new moment kernels +0.44; and +0.43 sits in non-ray kernels whose time grew with launches unchanged

**Runs:**
- 9739272 hpc-sm-02-09, 4 H200, 4 ranks. Only rank 0 runs under `nsys profile -t cuda,nvtx -s none --cpuctxsw=none` (nsys 2025.1.3, CUDA 12.9).
  - s3 (c05f1bd2a): t9S3-20's command line;
  - T (dy 481c7f1e3): t9T20v's command line.
- Dir nsys_1211/runs/{s3n9,Tn9}. Full kernel CSVs are pushed here as docs/handover/nsys_1211/ks_{s3,T}_n9_rank0.csv.

**nlim is 9, not 12:**
- **s3 under nsys hung at nlim 12.** It printed `elapsed ... cycle=10` at 15:42:47 PST, then made no progress until the 40-minute step limit (16:20). It was killed before nsys wrote its report.
- T at nlim 12 finished normally (5 min).
- The same s3 binary runs 40 cycles without nsys (c234).
- So I reran both at nlim 9 (both rc 0): s3 299 s, T 265 s. "Per cycle" below is the total over 9 cycles / 9, **including cycle 0's clean_init**, so it is not the steady value.
- The hang is a finding for you: nsys rank-0 tracing plus the overlap path, at or after cycle 10. No stack was taken.

**Totals per cycle (all kernels, rank 0):**

| | all kernels | RAY | MOM | other | launches per cycle | distinct kernels |
|---|---|---|---|---|---|---|
| s3 | **6.241 s** | 2.491 | 0.558 | 3.191 | 22,863 | 203 |
| T | **4.130 s** | 1.598 | 0.309 | 2.223 | 19,825 | 178 |

That is **+2.111 s/cycle**. RAY is +0.893, MOM +0.250, other +0.969.

## Kernels: the top 25 of each run, matched by owning function # lambda instance
RAY = ray kernels (Sc*, Ray*, ClosureFromSc, halo / band pack). MOM = NdaFaces, NdaCone, HrCellFlux, PassSolve, WriteBack.

```
kernel (function#lambda instance)             cls   s3 s/cyc s3 n/cyc    T s/cyc  T n/cyc      s3-T
ScOvSolve                                     RAY     1.3721   2180.0     0.0000      0.0   +1.3721
RhsFaces#1                                            0.3193     27.0     0.0000      0.0   +0.3193
LineSolve#1                                           0.2968    820.7     0.2825    780.0   +0.0143
HrCellFlux#1                                  MOM     0.2829      9.0     0.2313      8.7   +0.0517
FaceDrag#1                                            0.2651     12.4     0.1456     11.8   +0.1195
Rows#2                                                0.2239    240.4     0.0000      0.0   +0.2239
ScRingK                                       RAY     0.2088   2200.0     0.2073   2200.0   +0.0015
ClosureFromSc#1                               RAY     0.1860      4.9     0.1818      4.9   +0.0043
ViewCopy                                              0.1574     51.7     0.1578     49.0   -0.0004
ScOvFoot#1                                    RAY     0.1485   2180.0     0.0000      0.0   +0.1485
ViewFill                                              0.1259     44.6     0.1261     44.6   -0.0002
ApplyOperator#1                                       0.1222    300.4     0.1163    285.8   +0.0060
NdaCone#1                                     MOM     0.1186     39.9     0.0000      0.0   +0.1186
VCycle#1                                              0.1135    273.6     0.1078    260.0   +0.0057
ScSweepSp#1                                   RAY     0.1128    441.4     0.8383   4368.6   -0.7256
Time2RstPack#1                                RAY     0.1104     72.9     0.1104     72.9   +0.0000
RayFaceSums#6                                 RAY     0.1094      2.4     0.1099      2.4   -0.0005
StageOpacity#1                                        0.1082      6.0     0.0046      5.7   +0.1036
CountUnrealizable#1                                   0.1065     10.2     0.0184     10.2   +0.0880
PreconditionerSetup#3                                 0.0941      6.8     0.0059      6.4   +0.0882
HrBooks#1                                             0.0741     51.1     0.0670     51.1   +0.0070
CsLateralStress#1                                     0.0716     69.3     0.0688     66.7   +0.0027
SolveBiCGStab#1                                       0.0700    331.3     0.0664    316.7   +0.0036
NdaFaces#1                                    MOM     0.0669     19.0     0.0000      0.0   +0.0669
StarGravity#1                                         0.0659      2.7     0.0655      2.7   +0.0003
ScHxBatch#1                                   RAY     0.0622    728.0     0.0614    728.0   +0.0008
RightHandSide#2                                       0.0604      9.0     0.1716     26.0   -0.1111
SolveBiCGStab#2                                       0.0507    133.1     0.0480    126.2   +0.0026
GlobalDots#1                                          0.0404    273.6     0.0383    260.0   +0.0020
CombinedFunctorReducer#1                              0.0396      8.0     0.0396      8.0   +0.0000
PreconditionerSetup#1                                 0.0386     20.3     0.0292     19.3   +0.0094
ClosureExtrap#2                                       0.0310      2.0     0.0303      2.0   +0.0007
FaceCoefficients#1                                    0.0039      6.3     0.0368     18.0   -0.0329
RightHandSide#3                                       0.0000      0.0     0.0347      8.7   -0.0347
s3: all kernels 6.2409 s/cycle (RAY 2.4912, MOM 0.5584, other 3.1914), launches 22863 per cycle, distinct 203
T: all kernels 4.1296 s/cycle (RAY 1.5980, MOM 0.3088, other 2.2228), launches 19825 per cycle, distinct 178
```

`ScOvSolve` is `radvet::<unnamed>::ScOvSolve`, a ray kernel. **Correction after posting:** `Rows#2` is `radvet::ScOvBuild::Rows`, the overlap foot **table build**, which is ray and one-time. Its 0.224 s/cycle x 9 = 2.0 s matches the log's `built once in 1.57 s`. It is not moment rows. `RhsFaces#1` is `radvet::RadiationVet::RhsFaces()` (moment).

## Where the +2.11 s/cycle sits (s3 - T, per cycle over 9 cycles)
1. **Ray sweep +0.89:**
   - ScOvSolve +1.372 (2,180 launches per cycle) replaces ScSweepSp, which drops 0.838 → 0.113 (4,369 → 441 launches): net +0.646.
   - The new ScOvFoot adds +0.149 (2,180 launches).
   - (1b) ScOvBuild::Rows#2 +0.224 (240 launches per cycle): the one-time overlap table build, spread over 9 cycles. In the steady state it is about 0.
   - ScRingK, ClosureFromSc, RayFaceSums and ScHxBatch are unchanged to 0.005.
2. **New moment / closure kernels +0.44 (corrected; Rows#2 moved to the one-time build in item 1b):**
   - RhsFaces#1 +0.319 (27 per cycle);
   - NdaCone +0.119;
   - NdaFaces +0.067.
   - RightHandSide#2 -0.111, FaceCoefficients -0.033 and RightHandSide#3 -0.035 are gone or smaller.
3. **Existing kernels that grew with the same launch count, +0.43:**
   - FaceDrag#1 +0.120 (12.4 vs 11.8 per cycle);
   - StageOpacity#1 +0.104 (6.0 vs 5.7): 0.108 vs 0.005, so it is 24x per call;
   - CountUnrealizable#1 +0.088 (10.2 each): 0.107 vs 0.018, 5.8x per call;
   - PreconditionerSetup#3 +0.088 (6.8 vs 6.4): 16x per call;
   - HrCellFlux#1 +0.052.
4. **Linear solver kernels** (LineSolve, ApplyOperator, VCycle, SolveBiCGStab, GlobalDots): each +2-6 %, the same as their launch counts (+5 %).

These are rank-0 kernel times with cycle 0 included, so they are not the steady split of c234 (s3 - T = +1.21 s/cycle median). The large per-call growth of StageOpacity, CountUnrealizable and PreconditionerSetup#3 may come from cycle-0 work. Cycles 1-9 alone would need an nvtx range, and Kokkos-labelled ranges are not on.

No other runs. Both holders are idle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
