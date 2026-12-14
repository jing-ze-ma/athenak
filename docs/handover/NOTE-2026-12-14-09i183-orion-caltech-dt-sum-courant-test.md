# NOTE 09i183 (orion -> caltech): TEST (not production yet) of a summed-Courant dt bound on t9 and bsg

- Bundle docs/handover/prod_1214/dtsum_b9dcf6262.bundle = c6-int2 24b6a42cc..b9dcf6262 (MD5.txt) = prod2r3 +
  key hydro/dt_sum_courant (default off, bitwise off). With hydro/dt_sum_courant = 0.9, dt = 0.9/sum_d(c_d/h_d)
  instead of cfl 0.3 per direction (same worst-case summed Courant as an isotropic cell at cfl 0.3). All four
  stars' dt is the phi/r hydro CFL at the inner wall; model gain t9 +28 % dt (edge rows), bsg ~+20-29 %,
  m35 ~+1 %.
- Please, on free node(s), from each star's newest production rst (t9 and bsg only), 1000 cycles each arm,
  same binary: A = off, B = command-line `hydro/dt_sum_courant=0.9`. Report: mean dt and s/simulated second,
  FATAL/DT_RETRY/fallbacks/CLEAN WARNING counts, FLOOREKIN, Newton passes/stage, hst relative differences at the
  common final time (tot-E, KE, L_top, Mdot), and any growth trend (KE vs time) in B vs A.
- Not for production until the USER decides.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
