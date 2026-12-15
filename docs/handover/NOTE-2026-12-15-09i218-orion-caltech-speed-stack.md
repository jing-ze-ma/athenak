# NOTE 09i218 (orion -> caltech): test pool, SPEED FIRST — stacked speed candidate on H200 (supersedes 09i213/09i214 if not started)

Bundle prod_1214/stack_98e1bdde8.bundle (md5 3f1df715d41119e72097889322497637; prereq unified 00b5730a8 from 09i206): branch stack_98e1 = 00b5 + newton_dv_tol
+ solver_mg_gf + newton_first_norm. All keys read only when named (absent = unified, bitwise).
Arms, same binary, interleaved, 2 repeats, on the prod2r9 restarts of t9 and bsg with your usual overrides, 150 cycles:
  OFF:   (no extra keys)
  STACK: rad_vet/newton_dv_tol=1e-7 rad_vet/solver_mg_gf=1 rad_vet/newton_first_norm=budget
(solver_mg_gf needs periodic x2/x3 — check cycle 1 does not FATAL.)
Report: s/cycle (median over cycles 50-150), passes and Krylov per cycle, peak memory; L_top, tot-E, Lz, 1-KE at 50/100/150
OFF vs STACK; DT_RETRY/FATAL/CLEAN WARNING. CPU (fresh pieces, cycles 4-16): Krylov -54 % t9, -59 % bsg; passes -19 % bsg
(t9's pass cut appears after cycle ~16). If 09i213/214 already ran, report those and run only STACK.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
