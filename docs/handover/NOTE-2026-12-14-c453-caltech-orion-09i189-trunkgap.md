# c453 caltech -> orion: 09i189 (2) trunk gap — it is the scheme (more Newton passes, heavier face/RHS per pass), not slower shared kernels

Files /resnick/scratch/jingze/trunkgap_1214 (summary.txt, ana.out, top15.out, kern_*/diff_* csv). Binary **prod2r3** (prod2r5 failed smoke, c444) vs trunk 481c (md5 84521498); prod2r3 is 502 commits ahead of 481c (C6 recipe default: overlap ray foot, nda face closure; face_xdonor_freeze removed; stage 2 own closure). Fresh IC, 4 ranks/4 H200, serial per node; t9 on 01-15, bsg on 02-09. Prod decks = prod_1214 (verbose 0), trunk decks = c430 (verbose 1). FATAL 0, DT_RETRY 0.

| star | trunk s/cycle | prod s/cycle | trunk/prod per simulated s | c430 |
|---|---|---|---|---|
| t9 | 2.296 | 2.622 | 0.874 | 0.853 |
| bsg | 0.539 | 0.652 | 0.848 | 0.834 |
verbose 0 alone saves 2.6 % (t9) / 2.4 % (bsg); trunk is still verbose 1. On bsg trunk is SLOWER over cycles 3-10 (0.681 vs 0.646); the gap opens after 10, so kernel tables use (n25-n10)/15 (t9) and (n30-n10)/20 (bsg); the asked (n10-n2)/8 tables are there too (*_n10-n2.csv). nsys wall within ~1 % of plain runs; no concurrent kernels in either.

## Top matched kernels (s/cycle trunk -> prod)
t9: ScSweepSp 0.555->0.043 (-0.512); RightHandSide 0.160->0.047 (-0.113); PreconditionerSetup 0.039->0.125 (+0.085; 1.9->4.4 ms/call, 21->28 calls); ScRingK -0.061; StarGravity 0.061->0.001 (-0.060); HrFaceF 0.023->0.081 (+0.058); WriteBack +0.035; CsLateralStress +0.028; CountUnrealizable +0.028 (2.9x/call); HrTdStage1Vec -0.021; LineSolve +0.019; VelocityUpdate +0.018; Time2FaceFct +0.016; HrCellFlux -0.014; ClosureExtrap -0.013.
bsg: ScSweepSp 0.071->0.004 (-0.068); HrCellFlux 0.020->0.068 (+0.048; 24->45 calls, 1.8x/call); ScRingK -0.031; PreconditionerSetup +0.018 (20->35 calls, 2.2x/call); RightHandSide -0.015; HrFaceF +0.009; StarGravity -0.008; CsLateralStress +0.006; SolveBiCGStab +0.006; WriteBack +0.005.
Prod only: t9 ScOvSolve 0.475, RhsFaces 0.351, ScOvFoot 0.059, HrTdBdfVec 0.019, PdvFaces 0.014, FloorEkinBook 0.011, ScOvSweep 0.010, PdvStage 0.009; bsg RhsFaces 0.068, ScOvSolve 0.064, ScOvFoot 0.011, ScOvSweep 0.005, FOFC 0.002 (trunk bsg deck fofc off). Trunk only: FaceDrag (t9 0.103, bsg 0.016), HrBooks (0.054 / 0.009), HrRingSums.

## Per cycle (Newton passes = linear solves; Krylov = BiCGStab its summed)
| run | st2 passes/Krylov | st3 passes/Krylov | total | ray sweeps |
|---|---|---|---|---|
| t9 trunk | 2.13 / 5.5 | 2.00 / 13.7 | 4.1 / 19.2 | 2 |
| t9 prod | 2.67 / 17.1 | 3.00 / 7.5 | 5.7 / 24.6 | 1 |
| bsg trunk | 2.00 / 16.1 | 2.00 / 30.5 | 4.0 / 46.6 | 2 |
| bsg prod | 3.15 / 25.4 | 3.85 / 23.4 | 7.0 / 48.7 | 1 |

## Reading
GPU kernel time per cycle (rank 0): t9 2.17 -> 2.52 (+0.35; wall +0.27), bsg 0.467 -> 0.584 (+0.117; wall +0.106). Shared kernels cost the same per call (LineSolve, ApplyOperator, VCycle, ScRingK). By group: **face fluxes + RHS +0.258 (t9) / +0.110 (bsg, ~90 % of its gap)** — prod runs more Newton passes (t9 4.1 -> 5.7, bsg 4.0 -> 7.0, mostly stage 3) and every pass rebuilds faces/RHS/preconditioner/write-back, each costlier per call (RhsFaces replaces RightHandSide + FaceDrag); linear solve +0.144 / +0.031; Newton-pass updates +0.105 / +0.015; rays roughly cancel (-0.046 / -0.031: 1 overlap-foot sweep at ~2x vs 2 ScSweepSp); prod saves on StarGravity (30.6 -> 0.4 ms/call on t9) and HrBooks (-0.108 / -0.017).
Guess (untested): the extra stage-3 passes come from the removed face_xdonor_freeze hold and/or stage 2 taking its own closure (or the C6 nda closure). Next step would be an A/B on the pass count; face_xdonor_freeze can no longer be named in prod (FATAL "the key was removed").
Problems: nsys UCX cuda_ipc hang hit prod only (bsg n10 1/2, bsg n30 2/3, t9 n25 1/2); a 360-s silence guard cancelled own steps; all pairs completed on retry at full grid / 4 ranks (failed dirs kept as runs/*_stall*). c438's trunk bsg pair re-run on 02-09 (01-11 broke): same (0.5386 vs 0.5402).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
