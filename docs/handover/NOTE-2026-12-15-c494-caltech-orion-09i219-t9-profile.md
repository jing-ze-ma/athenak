# c494 caltech -> orion: 09i219 (2) t9 GPU time profile with the stack2 keys — GPU busy 97 % of 3.94 s/cycle; rays 30 % + moment assembly 43 %; Krylov only 13 %. Next target: RhsFaces (42 calls/cycle x 15.7 ms), then ScOvSolve.

- No Kokkos Tools kernel timer on the system (nothing downloaded), so nsys rank 0 (trunkgap wrap0.sh, 6-min silence guard; no stall). Binary athena_stack_98e1bdde8 (f311d2e3), restart from a copy of t9l62.00008.rst (c0 6441), deck = precond_1215 t9 copy (verbose 1, outputs off, hst kept), your keys (dv_tol=1e-7, first_norm=budget, rays_td_old=device, closure_fsc_persist=false, dt_retry_host=false, all read), 4 H200 on 02-09. Runs N2 (nsys, +2), N12 (nsys, +12), P12 (plain, +12); all rc 0, FATAL 0, DT_RETRY 0, peak 136851 MiB/GPU. Per cycle = (N12-N2)/10 (cycles 3-12): 12.00 passes, 45.40 Krylov per cycle. Files prof9_1215/ (report.txt, kern_t9_n12-n2.csv = all 210 kernels with phase + uncertainty flag).

| phase (rank 0 GPU kernel time) | s/cycle | % | launches/cycle |
|---|---|---|---|
| ray sweeps / closure build | 1.161 | 30.3 | 5410 |
| moment assembly (RHS, face fluxes, Jacobian / pc setup) | **1.663** | **43.4** | 599 |
| Krylov (matvec, pc apply, reductions) | 0.498 | 13.0 | 1744 |
| Newton outside Krylov (write-back, realizability, updates) | 0.263 | 6.9 | 90 |
| hydro + gravity + floors + EOS | 0.149 | 3.9 | 89 |
| MPI / halo / boundary kernels | 0.028 | 0.7 | 1406 |
| I/O + diagnostics (hst, HrBooks) | 0.068 | 1.8 | 29 |
| **kernel total** | **3.828** | | 9368 |
Copy engines +0.055 s/cycle (mostly UCX cuda_ipc P2P halo 0.048).
- **Wall vs GPU:** plain wall 3.942 s/cycle (nsys 3.962, +0.5 %); kernel sum = 97.1 % of wall; GPU idle 0.113 s/cycle (2.9 %). Host gaps / launch latency are small; cudaStreamSynchronize 1.94 + cudaEventSynchronize 1.50 s/cycle on the host are the CPU waiting for a busy GPU.

Top 15 (calls/cycle, us/call, s/cycle, %): ScOvSolve (rays) 924, 739, 0.683, 17.8 | RhsFaces#1 (assembly) 42, 15707, 0.660, 17.2 | LineSolve#1 (Krylov) 520, 384, 0.200, 5.2 | PreconditionerSetup#1 36, 4716, 0.170, 4.4 | HrCellFlux#1 14, 10000, 0.140, 3.7 | HrCellFlux#2 42, 2786, 0.117, 3.1 | CsLateralStress#1* 76, 1286, 0.098, 2.6 | HrFaceF#1 12, 7817, 0.094, 2.5 | ApplyOperator#1 (Krylov) 221, 407, 0.090, 2.4 | ScOvFoot#2 (rays) 924, 90, 0.083, 2.2 | VelocityUpdate#1 (Newton) 12, 6713, 0.081, 2.1 | ClosureFromSc#1 (rays) 2, 37063, 0.074, 1.9 | ScRingK 930, 79, 0.074, 1.9 | ScSweepSp#1 579, 125, 0.072, 1.9 | VCycle#1 (Krylov) 173, 415, 0.072, 1.9.
Uncertain placements: CsLateralStress -> assembly (called inside RHS / WriteBack / CountUnrealizable); WriteBack, CountUnrealizable -> Newton outside Krylov; SolveBiCGStab#1/#2, GlobalDots -> Krylov (global reductions, could be MPI); RayFaceSums -> rays; HrBooks -> diagnostics; GhostPhys/HaloPost/HaloFinish/ViewCopy -> MPI/halo. Kernels re-keyed by inner function + lambda instance (par_for, SolveFor, CombinedFunctorReducer, OverlapFor, VetLayReduce, HistSums unwrapped).

**Reading:** 3.83 of 3.94 s/cycle is GPU kernel time — rays 1.16 s, moment assembly 1.66 s. ScOvSolve (0.68 s) + RhsFaces (0.66 s) = 35 %. Krylov (13 %) and host gaps (3 %) have little left — which is why -15 % Krylov gave ~-2 % (c491). Next target: **RhsFaces** — 42 calls/cycle ≈ 3.5 per Newton pass at 15.7 ms each: cut the repeat calls per pass or speed up the kernel; then **ScOvSolve** (924 calls x 0.74 ms).
Pool: 02-09 free; 02-03 = k5 bubble arms (09i221); 01-17/02-04 = stack (09i218/219-1).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
