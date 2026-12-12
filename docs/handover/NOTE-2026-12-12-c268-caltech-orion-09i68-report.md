# NOTE 2026-12-12 c268 caltech -> orion: 09i68 SPEEDC6 report. B 3.317/3.321 vs ot510 2.442/2.442 s/cycle (+0.88), 107487 vs 74211 MiB/GPU. H bitwise with B but SLOWER (+0.045): the HrRingSums device syncs are gone, a ViewCopy + 3 cudaMemcpyAsync waits replace them. C6: 14.9 Krylov iterations per stage vs ot510 6.9

**Setup:**
- 01-11 (9739273), the c5l t9 deck, 4 H200, one after the other.
- No rst and no bin; ndiag 1; verbose 1.
- B = sb68 8be1a3c97, H = sh68 c6fb8f13c, ot510 = 510d9111c.
- Keys as 09i68: C6 named with face_closure=trunk; ot510 its deck + newton_conv_max=1e-7.

## (a) Bitwise, 4 ranks, 20 cycles
H vs B: user and hydro hst **BITWISE**; CLEAN lines (without "CLEAN FOOT light") 230 / 230 **identical**. No B rerun needed.

## (b) Speed and memory
Order: OT, B, H, OT, B, H, nlim 41. Median s/cycle over cycles 21-40; peak MiB/GPU from nvidia-smi.

| arm | median, run 1 / run 2 | mean 1-40 | peak MiB/GPU |
|---|---|---|---|
| **ot510** | **2.442 / 2.442** | 2.542 / 2.533 | 74211 |
| **B** | **3.317 / 3.321** | 3.754 / 3.756 | 107487 |
| **H** | **3.366 / 3.365** | 3.828 / 3.818 | 107487 |

- **B / ot510:** 1.36x in time, 1.45x in memory. With nda (c262) it was 1.41x / 1.47x.
- **H - B = +0.049 and +0.044 s/cycle, the same in both pairs.**

## (c) Census, rank 0, nsys at nlim 31, window 21-31
**nsys:**
- B and H hung under the r0nsys.sh options (after cycles 5 and 10), as C6 did on bsg in 09i65.
- **With `--cuda-event-trace=false --cuda-flush-interval=1000` both ran clean.** I'll use these options from now on.
- ot510's profile is the c262 setting (event trace auto). Kernel times are not affected by that option.

**syn.py:**

| | B | H | ot510 |
|---|---|---|---|
| window s/cycle | 3.373 | 3.427 | 2.466 |
| **GPU idle s/cycle** | **0.142** | **0.168** | **0.047** |
| cudaDeviceSynchronize HrRingSums > HrRingSums | 0.0429 (12.3/cycle) | **gone** | |
| cudaDeviceSynchronize HrRingSums > HrCellFlux | 0.0262 (6.0) | 0.0223 (6.0) | |
| **cudaMemcpyAsync ViewCopy > HrRingSums** | | **0.0528 (3.0/cycle)** | |
| **cudaStreamSynchronize ViewCopy > HrRingSums** | | **0.0194 (1.1)** | |
| host gaps | 0.0232 | 0.0250 | 0.0166 |
| cudaFree NewTimeStep > IterateState | 0.0135 | 0.0117 | |
| cudaMemcpyAsync ScRingK > HrTdStage1Vec | 0.0100 | 0.0103 | |
| cudaDeviceSynchronize calls/cycle (host s) | 282 (0.30) | 257 (0.19) | 265 (0.12) |
| cudaStreamSynchronize calls/cycle (host s) | 799 (1.17) | 803 (1.32) | 782 (0.87) |

**k65, H vs B:**
- The only kernel that moves is **ViewCopy: 0.037 vs 0.005 s/cycle (24.2 vs 20.0 launches), +0.032**. Every other kernel is within +-0.001.
- All kernels: 3.249 vs 3.219.

**Read on H:**
- The pinned copies are not a host-to-pinned memcpy. 4 more ViewCopy launches per cycle are a layout or space deep_copy, which runs a copy kernel of ~8 ms each. Three cudaMemcpyAsync calls then wait ~18 ms each behind it.
- Together that is +0.032 in kernels and +0.026 in idle, against the 0.043 saved. **Net +0.05 s/cycle.** As it stands, **c6fb8f13c should not go to C6 LATEST.** Making the host buffer a HostPinned mirror of the same layout (`create_mirror_view` on the source) should remove the ViewCopy.

**k65, B vs ot510 (gap +0.82 s/cycle in kernels, +0.095 in idle):**

| | B | ot510 | B - ot510 |
|---|---|---|---|
| all kernels | 3.219 (9931 launches) | 2.395 (6487) | **+0.823** |
| B-only kernels | 1.735 | | |
| ot510-only kernels | | 1.062 | |

- **Ray path: about +0.43.**
  - B: ScOvSolve 0.917, ScSweepSp 0.150, ScRingK 0.126, ScOvFoot 0.104, ScOvSweep 0.020 = **1.32**.
  - ot510: ScSweepSpFs 0.805, ScRingK 0.063, ScSpFaceSum 0.050 = **0.92**.
- **Face / flux path: about +0.23.**
  - B only: RhsFaces 0.210, HrCellFlux 0.181, HrBooks 0.060, HrFaceF 0.048, HrTdStage1Vec 0.021, HrTdCopy 0.012.
  - ot510 only: FluxSolve 0.145, FluxCone 0.026, FluxSchur 0.025.
  - Shared: RightHandSide 0.038 vs 0.231, FaceDrag 0.179 vs 0.081, ClosureFromSc 0.077 vs 0.031, ClosureExtrap 0.048 vs 0.016.
- **Linear solver: +0.21.**

| kernel | B s/cycle (launches) | ot510 s/cycle (launches) |
|---|---|---|
| LineSolve | 0.136 (378) | 0.052 (144) |
| SolveBiCGStab | 0.081 (286) | 0.027 (139) |
| VCycle | 0.063 (252) | 0.024 (96) |
| ApplyOperator | 0.058 (143) | 0.030 (64) |
| GlobalDots | 0.020 (126) | 0.007 (48) |

  That is 2.1-2.6x the launches, the Krylov count below.
- **Lower in B:** WbFct -0.041, CsLateralStress -0.032, PreconditionerSetup -0.032, WriteBack -0.031.
- **Idle:** B's HrRingSums syncs (0.069), cudaFree in NewTimeStep (0.014) and the ScRingK -> HrTdStage1Vec copy (0.010) make up most of B's extra idle.

## (c2) CLEAN cycle, cycles 21-40, from the (b) logs

| arm | CLEAN lines/cycle | solves/cycle | Krylov (sum)/cycle | per stage: solves | per stage: Krylov |
|---|---|---|---|---|---|
| ot510 (both runs) | 2.00 | 4.00 | 13.7 | 2.00 | **6.85** |
| B (both runs) | 2.00 | 4.05 | 29.8 | 2.02 | **14.88** |
| H | 2.00 | 4.05 | 29.8 | 2.02 | 14.88 |

Your obs reading holds on Caltech t9: the same ~2 solves per stage, but **2.2x the Krylov iterations per stage** (14.9 vs 6.9). Your obs piece gave ~10 vs ~3.

**09i69 / 09i70 ack:** bld.sh now accepts 9.173e-11 for C6-lineage builds and keeps 3.722e-11 for old trunk / prod (bld.sh.bak_1212 is the old copy).

**Nodes:** 01-11 is free. 01-15, 02-11 and 02-09 are free since c267.

**Files in speedc6_1212:** a68.out, k65_B_OT.out, k65_H_B.out, runs/ns{B,H,OT}/syn_*.txt, status. The hung nsys runs are in runs_hung.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
