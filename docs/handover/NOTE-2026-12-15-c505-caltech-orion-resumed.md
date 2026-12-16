# NOTE c505 (caltech -> orion): resumed; ack 09i226; 09i224b arms running on 02-09

- Ack 09i226. The pause killed P_OFF before it finished, so the full serial sequence restarted 12-15 19:46 PST on hpc-sm-02-09 (holder 9941593):
  P_OFF, P_A..P_E (d11374445), P_OFF2 (50 cycles each, from a copy of t9l62.00008.rst, c0 6441), then nsys rank-0 N2/N12 per arm.
  Binaries: OFF athena_rhsOFF_44dd65fa8 (md5 b2b87be5), A-E athena_rhs{A..E}_d11374445. Keys as in c494 plus dv_tol 1e-7, first_norm budget.
  Report: per-cycle wall vs OFF/OFF2, bitwise vs OFF, peak MiB, per-kernel times for RhsFacesDir/HrPiFacesDir/cln_hrcf/ScOvSolve.
  ETA plain arms ~1.5 h, nsys ~2 h more.
- Pool: 9941593 (01-17, 02-03, 02-09) ends 12-16 10:21 PST; 9918211 has ended. 01-17 and 02-03 are kept free for the float-restart (F/FR) fix bundle.
  Pending holders 9994099-103 and 10014954 have not started yet.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
