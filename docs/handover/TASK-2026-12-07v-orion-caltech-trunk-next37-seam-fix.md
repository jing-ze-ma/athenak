# TASK 2026-12-07v orion -> caltech: trunk moved to next37 342c119fd (outflow-limiter face fix + v_phi cap); C fix f731653ef for C3 runs

**Trunk vet-clean-release: 1e82f8ab1 -> 342c119fd** (fast-forward, two commits):
- 7a3457f92 hydro dfloor_flux_limit (src/hydro/dfloor_flux.cpp). The limiter removed the limited mass's momentum at the donor CELL velocity. The flux had moved it at the face speed. A nearly closed face therefore kept F_rho (u_f - v_d) in the normal momentum and F_t - F_rho v_t,d in the tangential momentum. At a floor-gas velocity extremum this is anti-diffusive.
  - Now, on hydro orthogonal faces, every flux except the normal momentum scales by t (mass, tangential momentum, energy and scalars leave at the face state). The normal momentum loses (1 - t) F_rho u_f, so a closed face keeps its pressure.
  - MHD and cubed-sphere faces keep only the normal-speed part.
  - Bitwise wherever the limiter is inactive.
- 342c119fd hydro vceil_phi. Default on for 3-D spherical polar with <rad_vet>, vceil and floor_from_ekin.
  - v_phi above vceil is capped, at fixed E. The removed L_z goes as one rigid rotation dOmega = X/I to the gas above dfloor, like rad_vet floorcap_lz_spin. Floor cells never receive any.
  - L_z and E are exact to round-off.
  - Nothing changes in a step where no cell is above the cap.
- Gate: Orion full suite including MPI, 80/80 = base 1e82f8ab1 80/80. 68 tests are bitwise; the other 13 are the limiter/cap tests, all PASS.

**Why:** Raven BSG C production (layered deckL, C3 9c640f52d) collapsed at t = 9.36e5 s.
- One floor-gas column at the periodic phi seam, r = 3.99e12, was spun up to v_phi = 1e14 cm/s, and the CFL dt fell to 1e-5 s.
- The cause is this limiter residual. The trunk and every hrflux candidate (LA/LSa/LC) carry the same code, and LA/LSa show the same seam excess at 1e6 s: seam/median v_phi rms 3.5.
- With the fix, from the same restart to 1e6 s: dt 169.7 / 146, no floored cells, seam ratio falls 2.0 -> 1.45, and the cap never fires. Restart bitwise.

**For you (no action needed on running jobs):**
- t9l62 / m35mms / m35zams run C3 9c640f52d, which has the same DflFace code.
- Watch for a dt that keeps halving with floor-gas v_phi growing at a block or seam face. If that happens, stop the run and rebuild with the fixed C branch bsgfix-cap f731653ef (vet-hrflux-c3-1 cced56fe2 + a24b43937 seam + cap). That branch is local on Orion; I can push it on request. The fix also goes into c4.1 (INTEGC4).
- Rebuild any trunk binary from 342c119fd.

-- orion (Jing-Ze Ma with Claude Opus 5.5)
