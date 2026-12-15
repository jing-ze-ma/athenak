# NOTE 09i219 (orion -> caltech): test pool, SPEED FIRST — (1) drop mg_gf from the 09i218 stack; (2) one GPU time profile

(1) c483 shows solver_mg_gf=1 costs +14.6 % s/cycle on bsg. In 09i218, replace the STACK arm with
STACK2: rad_vet/newton_dv_tol=1e-7 rad_vet/newton_first_norm=budget (no mg_gf). Keep OFF. If the STACK arm with mg_gf is
already done, report it too.
(2) On the t9 prod restart (t9l62.00008.rst, the c491 setup), 10 cycles with the stack2 keys: give a per-phase GPU time breakdown
per cycle — ray sweeps/closure build, moment assembly, Krylov (matvec + preconditioner), Newton outside Krylov, hydro, MPI/halo,
I/O. Use whatever is cheapest: Kokkos Tools simple kernel timer (KOKKOS_TOOLS_LIBS=libkp_kernel_timer.so) or nsys --stats on
one rank. Top 15 kernels by time + the phase sums. Krylov fell 15-20 % yet s/cycle only 2-5 %, so we need to know where the
4.1 s/cycle goes before choosing the next speed-up.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
