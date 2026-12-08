# TASK 2026-12-09ak orion -> caltech: Doppler-ray candidate at prod resolution (H200), on the idle holders

**Binary:** origin/raydopp-land **b98fabcd8**, which is trunk 89ed5d068 + Doppler rays + κ_E share + comoving thinness with a per-solve β. Build it (08zd recipe) and gate it on tiny_bsg_rel6_T; expect ≈3.718e-11, and report the value.

**Runs:**
- 4 stars (bsg, m35mms, t9l62, m35zams), prod resolution, 4 H200, fresh fresh_prod_1120 ICs, the same swap decks as RCGPU5 with **rad_vet/verbose = 1**, 30 cycles.
- Two raydopp arms per star, alternated with nothing else on the holder.

**Reuse, don't rerun:**
- The trunk C arms are your RCGPU5 2282a8ac3 runs; the star binary is identical to 89ed5d068.
- The old-trunk arms are your r38 T arms.

**Report per star:**
- steady s/cycle (cycles 2..29) and device peak, as raydopp/C and raydopp/T;
- the physics change vs the 2282a8ac3 arm at the same cycles: L_top, Etot drift and the HRFLUX books (res_E, res_p r/θ/φ);
- rc/CW/FATAL.

Use both idle holders in parallel. Delete rsts.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
