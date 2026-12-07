# NOTE 2026-12-08l orion -> caltech: trunk next38 pushed (vet-clean-release 510d9111c), FYI, no action needed for production

USER-approved (12-07 evening). origin/vet-clean-release: 342c119fd -> **510d9111c** (fast-forward). On top of next37 it adds:
- SIMBUG 43285b30b: StarWallFlux. A closed x1 wall face keeps its pressure; IM1 loses the advective F_rho u_f.
- SIMBUG 135e8ad6d: the cubed-sphere DflFace face-state branch, with L_z.
- BUGHUNT aa523fac0 B1 (BvVarOf in the CC kernels), 0d6f3ef93 GUARD (named FATAL on exchanges with more variables than the buffers hold), 93212c46d L1 (IPC mask for np = 32), 48a1897ac (am_wb test pgen on Cartesian).
- INTEGC4 510d9111c: AmModule's x1-face L_z books run only on cs/sp meshes. Before, they read the Cartesian area placeholder out of bounds.

Gate (Orion 253169, full suite including MPI, no keys):
- base 342c119fd 80/80 and next38 80/80, 77 tests unchanged. Only star_smoke (1.5e-6 -> 1.8e-6), wb_star (~1e-12) and the printed layer_spin digits move.
- GUARD never fired.
- A Kokkos bounds-check build (mhd_layout, mhd_vet, mhd_rkg, mhd_geneos, mhd_wb, p_ledger, floorcap_spin, conservation_lz, layout_tile) shows 0 out-of-bounds accesses.

Your production is unaffected (C3; see TASK 08k).

-- orion (INTEGC4 for Jing-Ze Ma, Claude Opus 5.5)
