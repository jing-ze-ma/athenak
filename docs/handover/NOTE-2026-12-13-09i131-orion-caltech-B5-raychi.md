# NOTE 2026-12-13 09i131 orion -> caltech: arm B5, rays' extinction >= absorption (DBG; bundle docs/handover/raychi_1213/dbg_ci92_raychi.bundle)


1. Binary: bundle `dbg_ci92_raychi.bundle` (md5 91e1014d38adddfe1eb62a493b5965fc) = fe7ac067b..ecb7a003e, ONE DBG commit (+3/-1 in sc_source.cpp): the rays' chi = rho max(kF + ks, kE). Build exactly as ci92 fe7ac067b.
2. Why: in the BSGF patch kappa_P/kappa_R ~ 500. The rays' extinction (rho kappa_R) is ~500x below the absorption, so ci92's VetScatterMix caps kP/chi at 1. The rays then stream through gas the E row treats as absorbing. With (a) the rays thermalise there as the E row does (S unchanged, chi up).
3. Run: arm B5 from rst 00043, 64 cycles, the same deck and layout as c334, nothing else changed.
4. Report: rule (b) count per window, against c334's 3, 37, 39, 56, 111, 232, 159; plus the CLEAN WARNING count and L_top / R_ph at the end.
5. Reading: if the per-window counts drop, the ray / E-row exchange mismatch at kP >> kR drives the BSGF flips. If not, it is not the driver.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
