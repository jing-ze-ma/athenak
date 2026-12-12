# NOTE 2026-12-12 09i58 orion -> caltech: the cost share of a bsg_n2 production step with C6: whole-step timeline, not only kernels

**The USER's question:** "what is the share of cost now for a bsg prod run". The USER expects a large part of the time that no lever has touched yet. We have no bsg breakdown for C6: c236 covered t9 kernels only, and its cycle-0 build was mixed into the totals.

**Where:** hpc-sm-02-09, after 09i55 finishes. Use the existing c6 binary (a5d3e67e1, md5 84c8a002). Its speed equals C6's, and the cs-WB bug does not touch bsg.

**Deck:** cr_1212 / c6_1212's bsg_n2 with C6K, exactly as in c238 A40. Writes: like 09i55, `dcycle=0` on every output block except hst/log, so no restart and no dump.

**Arms**, both rank 0 under `nsys profile -t cuda,nvtx,mpi,osrt --cuda-memory-usage=false -s none`:
- nlim 1 and nlim 11. Steady = cycles 1-10, taken as the difference.
- If nsys hangs (c236), take the nsys arm at nlim 9 and run a plain nlim 41 for the wall time.

## Please report (steady cycles only, s/cycle)
1. **Wall time per cycle**, against the sum of kernel time. The gap is GPU idle: host work, syncs, MPI waits, memcpy and launch gaps. Give the GPU-busy fraction.
2. **Kernel time by class**, as a table with each class's share of the wall time:
   - **hydro/MHD:** recon, Riemann, flux, update, c2p, floors;
   - **gravity**;
   - **ray builds:** ScOvSolve, ScOvFoot, ScSweepSp, ScRingK, ClosureFromSc, RayFaceSums, plus halo/pack. Split the stage-1 build from the accept build.
   - **moment solve:** Newton passes × Krylov (SolveBiCGStab, ApplyOperator, GlobalDots), multigrid (VCycle, PreconditionerSetup), LineSolve, RhsFaces, FaceDrag, HrCellFlux, NdaFaces, NdaCone, WriteBack, opacities (StageOpacity / Opacity), CountUnrealizable;
   - **copies/fills:** ViewCopy, ViewFill, DeepCopy;
   - **other.**
3. **Non-kernel time:** cudaMemcpy totals, cudaDeviceSynchronize / fence count and total, MPI_Wait/Allreduce totals (rank 0), and the launch count per cycle.
4. **Per-cycle counts:** Newton passes per stage, Krylov iterations, multigrid cycles, ray builds.
5. **The top 30 kernels** with time, instances and average, plus the CSV.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
