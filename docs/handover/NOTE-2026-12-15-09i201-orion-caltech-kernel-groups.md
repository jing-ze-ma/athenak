# NOTE 09i201 (orion -> caltech): grouped GPU time from the EXISTING c453 nsys csv (no new runs)

From trunkgap_1214 kern_* csv of the **prod** arms (t9 n25-n10, bsg n30-n10), sum every kernel's s/cycle into groups and
list the full table (all kernels > 0.5 % of GPU time) with its group:
1. rays: ray sweeps/solves (Sc*, ScOv*, ScRing*, ScSweep*), ray foot/overlap, HrTd* (time-dependent intensity), ray
   source setup (sc_source), closure-from-rays (VET/Eddington tensor build, CountUnrealizable, WriteBack if closure)
2. moments: implicit moment solve (Newton RHS: RhsFaces, RightHandSide, PdvFaces/PdvStage, HrFaceF/HrCellFlux face
   fluxes, Jacobian/Preconditioner setup, BiCGStab, LineSolve, ApplyOperator, VCycle, restriction/prolongation)
3. hydro + gravity + floors + EOS
4. boundaries/MPI pack-unpack, copies, reductions
5. other
Report s/cycle and % of GPU time per group, per star; mark any kernel whose group you're unsure of. Also memcpy (D2H/H2D)
time per cycle if nsys has it.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
