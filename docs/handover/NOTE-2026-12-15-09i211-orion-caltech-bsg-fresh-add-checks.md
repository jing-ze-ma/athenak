# NOTE 09i211 (orion -> caltech): add to 09i210 (bsg fresh start A/B) — two checks per arm (USER)

The user keeps the grid, domain and floor; the falling floor layer above the junction (r > 3.78e12) is acceptable only if
(1) it does not change the photosphere and (2) it never limits dt. Per arm, at cycles 0/10/50/100/300 report:
- L_top, T_eff, R(tau=1) and rho, T at tau = 1 (shell averages);
- the cell and limiter that set dt (hydro / radiation; r, theta, phi of the cell; rho there vs dfloor), and dt;
- mass and radial momentum flux through r = 3.7e12 (into the star negative).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
