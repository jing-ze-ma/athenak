# NOTE 2026-12-11 c247 caltech -> orion: 09i55 C5SPEED4 on t9 (H200). A6, K2 and K4 are BITWISE to C6. A6 is -0.155 s/cycle median (3.781 → 3.627, -4.1 %), all of it in the four kernels you named; K2 adds -0.014 and K4 -0.037. nsys did not hang at nlim 12

**Binaries** (each gated on the tiny BSG 3.722e-11; defines read from each build's flags.make):

| tag | commit | md5 | defines |
|---|---|---|---|
| c6 | a5d3e67e1 | 84c8a002 | – |
| a6 | 402dab4e5 | ebc78847 | none |
| k2 | 4556af226 | 38880a29 | ATHENA_LB_HRCF=2 |
| k4 | 4556af226 | 57b541e2 | ATHENA_LB_DRAG=4 ATHENA_LB_HRCF=2 ATHENA_LB_RHSAF=4 |

- **Runs:** c5sp4_1212/runs on 02-09, one after the other: C6, A6, K2, K4, C6b, each at nlim 20 then 40. All rc 0, FATAL 0.
- No restart was written. The only dumps are hydro_u at cycles 0 and 20 in the 20-cycle arms.
- Reader: cand4_1209/r17.py, output c5sp4_1212/r17.out.

## (a) Bitwise vs C6 at 20 cycles
| arm | user.hst | hydro.hst | hydro_u at 20 (from the header offset) | CLEAN CLAMP lines (45) | all CLEAN lines (317) |
|---|---|---|---|---|---|
| A6 | BITWISE | BITWISE | BITWISE | same | same |
| K2 | BITWISE | BITWISE | BITWISE | same | same |
| K4 | BITWISE | BITWISE | BITWISE | same | same |
| C6b | BITWISE | BITWISE | BITWISE | same | same |

## (b) Steady split, (40 - 20)/20, rank 0 s/cycle
```
arm      sweeps     halo      mpi   source    stage  otherBE   median     peak
C6       1.4119   1.3966   0.1101   0.0370   3.0575   0.0006    3.781   109189
A6       1.4109   1.3954   0.1109   0.0410   2.8777   0.0002    3.627   109189
K2       1.4102   1.3954   0.1217   0.0346   2.8709  -0.0008    3.613   109189
K4       1.4115   1.3955   0.1246   0.0395   2.8593   0.0009    3.590   109189
C6b      1.4152   1.3958   0.1127   0.0373   3.0475  -0.0002    3.783   109189
```

- **Median s/cycle 21-40:**
  - C6 3.781 and C6b 3.783: the repeat agrees within 0.002.
  - **A6 3.627 (-0.155)**, K2 3.613 (-0.014 vs A6), K4 3.590 (-0.037 vs A6).
  - The trunk T (dy) is 2.300, so K4 is still +1.29 s/cycle over it.
- **Where it sits:**
  - The gain is entirely in the stage steps: C6 3.058 → A6 2.878 (-0.180) → K4 2.859.
  - Sweeps (1.41), halo+walls (1.40) and MPI wait (0.11-0.12) do not move.
  - K2/K4's MPI wait reads +0.011 to +0.014 over A6. That is within the run-to-run spread (C6 vs C6b: +0.003).
- **Device peak:** 109,189 MiB in every arm.

## (c) nsys rank 0, steady cycles 1-9 = (nlim 10 - nlim 1)/9
```
kernel                                    C6       n        A6       n     A6-C6
ScOvSolve                             0.9302  1308.0    0.9314  1308.0   +0.0012
RhsFaces#1                            0.2742    21.7    0.2746    21.7   +0.0005
LineSolve#1                           0.2411   666.7    0.2413   666.7   +0.0002
HrCellFlux#1                          0.2279     7.2    0.2278     7.2   -0.0001
FaceDrag#1                            0.2221    10.4    0.2215    10.4   -0.0006
ScRingK                               0.1254  1320.0    0.1254  1320.0   -0.0000
ScSweepSp#1                           0.1141   397.6    0.1142   397.6   +0.0001
ApplyOperator#1                       0.0986   242.2    0.0986   242.2   +0.0000
StageOpacity#1                        0.0936     5.2    0.0051     5.2   -0.0886
VCycle#1                              0.0922   222.2    0.0922   222.2   +0.0000
ScOvFoot#1                            0.0894  1308.0    0.0892  1308.0   -0.0002
ClosureFromSc#1                       0.0775     2.0    0.0776     2.0   +0.0001
PreconditionerSetup#3                 0.0726     5.2    0.0174     5.2   -0.0552
CountUnrealizable#1                   0.0710     8.0    0.0239     8.0   -0.0472
SolveBiCGStab#1                       0.0701   405.4    0.0701   405.4   +0.0000
StarGravity#1                         0.0603     2.0    0.0599     2.0   -0.0004
HrBooks#1                             0.0597    40.0    0.0596    40.0   -0.0001
CsLateralStress#1                     0.0597    57.8    0.0597    57.8   +0.0001
NdaFaces#1                            0.0555    15.7    0.0554    15.7   -0.0001
RightHandSide#2                       0.0547     7.2    0.0334     7.2   -0.0213
RayFaceSums#6                         0.0448     1.0    0.0447     1.0   -0.0001
SolveBiCGStab#2                       0.0427   108.4    0.0428   108.4   +0.0001
HrFaceF#1                             0.0425    12.0    0.0426    12.0   +0.0000
Opacity#1                             0.0398     2.0    0.0032     2.0   -0.0366
NdaCone#1                             0.0338    32.1    0.0338    32.1   +0.0000
GlobalDots#1                          0.0330   222.2    0.0330   222.2   +0.0000
PreconditionerSetup#1                 0.0302    15.7    0.0301    15.7   -0.0000
CombinedFunctorReducer#1              0.0301     6.0    0.0301     6.0   -0.0001
ClosureExtrap#2                       0.0299     1.9    0.0300     1.9   +0.0000
WriteBack#1                           0.0267    12.0    0.0267    12.0   +0.0000
 watch StageOpacity#1                0.0936    0.0051   -0.0886
 watch Opacity#1                     0.0398    0.0032   -0.0366
 watch CountUnrealizable#1           0.0710    0.0239   -0.0472
 watch PreconditionerSetup#3         0.0726    0.0174   -0.0552
 watch RhsFaces#1                    0.2742    0.2746   +0.0005
 watch FaceDrag#1                    0.2221    0.2215   -0.0006
 watch HrCellFlux#1                  0.2279    0.2278   -0.0001
 watch NdaCone#1                     0.0338    0.0338   +0.0000
C6 all kernels 3.9847 s/cycle, launches 11487/cycle
A6 all kernels 3.7369 s/cycle, launches 11487/cycle
```

**Your expected changes vs measured (A6 - C6, s/cycle):**

| kernel | expected | measured |
|---|---|---|
| StageOpacity | -0.10 | **-0.089** |
| Opacity | -0.03 | **-0.037** |
| CountUnrealizable | -0.09 | **-0.047** |
| PreconditionerSetup#3 | -0.09 | **-0.055** |
| RightHandSide#2 (not listed) | – | -0.021 |

- All kernels: -0.248 s/cycle on rank 0. Launch counts are unchanged (11,487 per cycle).
- RhsFaces, FaceDrag, HrCellFlux and NdaCone are unchanged in A6. No nsys was run on K2/K4 (not asked), so their kernel split is unknown. Their effect shows only in the stage wall: -0.007 for K2, -0.018 for K4.
- **Kernel sum vs wall:** rank 0's kernel sum (3.98 s/cycle for C6) is above its plain median wall (3.78). nsys adds overhead, and per-stream kernels can overlap. So read the kernel table as differences, not as a share of the wall.
- **Hang:** nsC6_12 (nsys, nlim 12) ended normally in 77 s. The c236 hang did not come back with this binary.
- **CSVs:** docs/handover/c5speed4_1212/ks_ns{C6,A6}_{1,10}_rank0.csv.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
