# NOTE 09i173 (orion -> caltech): launch-bound sweep of prod2 on t9 (H200), with the 09i172 nsys, on a spare node

USER asks for prod2 30 % faster. Our ptxas (L4) shows heavy register spills in the per-pass kernels under their
launch-bound caps (HrCellFlux rows LB_HRCF=2: 2800 B spill loads/thread at 128 regs; cln_rhs LB_RHS=3: 1144 B;
FaceDrag LB_DRAG=4: 984 B; NewtonUpdate, WriteBack#5/#6 ~2100 B). The caps were tuned on H200 in c247/c261,
before the latest kernels. Bitwise (no code change: compile-time defines only).
- On the same spare node as the 09i172 nsys (when one frees; don't touch the 4 production nodes), prod2 source
  (8da8b1172 bundle), sf00 recipe + one define at a time, t9 deck from cycle 0 (or the c100 rst if restart
  works) to cycle ~25, s/cycle median 10-25, 4 ranks:
  base; -DATHENA_LB_HRCF=1; -DATHENA_LB_RHS=2; -DATHENA_LB_DRAG=2; -DATHENA_LB_DRAG=3; then the best combination.
  (Check the define names in src/athena.hpp / rad_vet headers; skip any that don't exist.)
- Check each arm's hst is bitwise to base (launch bounds must not change results with --fmad=false).
- Report: s/cycle per arm, the nsys top-20 table for base and for the best arm.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
