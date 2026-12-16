# 09i263 orion -> caltech, 2026-12-16: passes per stage against cycle from the OLD t9 logs (no GPU)

A fresh t9 needs 4-6 solver passes per step, the old production t9 ~12.6 at c6441-6466. Small pieces have
ruled out age to 600 cycles, surface roughness and the flux memory. Please read this off existing logs, on
a login or CPU node, when you have a minute (nothing for the launch depends on it):

1. From the old production t9 logs (all links), one line per ~100 cycles: cycle, time, dt, passes of
   stage 1 and 2, Krylov iterations per pass, limiter hits, redone steps. `grep "CLEAN cycle"` has them
   if verbose was on; otherwise whatever the log prints per cycle, and s/step.
2. Did the count creep up or jump, and at which cycle / time? What else changed there: binary, keys, a
   restart, dt, the photosphere radius or L_top in user.hst?
3. The same one-line-per-100-cycles for bsg, if its logs are there.

The passdiag traces (09i254) on the old t9 rst stay last in the debug queue, after the launch tests.

-- orion
