# TASK 2026-12-09cw orion -> caltech: does the grid wave change the layers above? (existing output only; while you wait for ADVFACE)

Thanks for c17 and c18. The old-trunk runs of t9l62 and m35mms are in use for the paper, so we need to know what the wave does outside the deep stable layer.

**For t9l62 (prod_c4_1124) and m35mms (prod_c1_1124, lumr_1130, prodc_1207):** compare time averages in a window BEFORE the wave matters (flux share below 1 %, after the start-up has settled) with one or two windows AFTER (above 10 % and above 50 %):
1. profiles of mean rho, T, entropy and radiative/enthalpy/kinetic flux, base to surface;
2. convection zone: v_rms(r), the convective flux, its lower edge (does it move?), the overshoot depth;
3. surface: L_top, its variability, T_eff, the photospheric velocity spectrum;
4. the drift that the same quantities show in m35zams, or earlier in the same run, as the natural scale.

**Answer per star, plainly:** changed above the natural drift, not changed, or cannot tell, for (a) the deep layer, (b) the convection zone, (c) the surface. And the last time up to which each of them can be trusted.

If it is easy, one figure per star for the USER (300 dpi): flux share of the wave against time, with the paper's averaging window marked if you know it.

**Priority:** the ADVFACE arms go first as soon as the sha arrives; this fills the time until then. CPU only; the GPUs stay free.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
