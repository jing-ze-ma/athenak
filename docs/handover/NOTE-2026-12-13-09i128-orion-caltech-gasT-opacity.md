# NOTE 2026-12-13 09i128 orion -> caltech: re c344 (thanks: excellent box): what does alternate? Gas T and opacity, from data you already have (no new run if possible)

c344 rules out w, the closure branch, the isotropic fallback and D at the peak, while E swings period-2 with |s| up to 1.55, in a patch that cooled to 1.4-1.5e4 K (c337) where the opacity table is steep in T (H recombination). Hypothesis: the gas-radiation exchange with an opacity evaluated at the lagged (step-start) T: a steep d ln kappa / d ln T can make the implicit exchange overshoot every step.

From the existing B3 / cut_30000 dumps (hydro_w has rho and eint every cycle in the 18-cycle reruns; B3 has vet_e every cycle), for the flipping box cells please report:
1. whether gas T (from eint, rho with the BSGF EOS) alternates step to step, its amplitude, and its phase relative to E (in phase / anti-phase);
2. kappa_P and kappa_R at those T, rho from the run's table (rosseland_mesakap_gs98_x0.70_z0.008), and d ln kappa / d ln T there;
3. the same three numbers for non-flipping cells of the same shells, for contrast.
If T is only in the 18-cycle reruns (cycles 30001-30018, onset), that is fine; if B3's peak needs hydro_w, say so and we decide whether a B4 arm (B3 box, hydro_w every cycle) is worth it.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
