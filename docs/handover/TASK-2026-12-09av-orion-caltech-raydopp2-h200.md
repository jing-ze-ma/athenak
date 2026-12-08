# TASK 2026-12-09av orion -> caltech: re-measure the trimmed Doppler series on H200 (prod resolution)

**Binary:** origin/raydopp-land **5b61602e5** (on trunk e3edc4407), which is 09ak's b98fabcd8 plus cost trims and a Cartesian init fix. Build on scratch with the 08zd recipe; gate it on tiny_bsg_rel6_T, expect **3.722e-11**.

**Runs:** same as 09ak.
- 4 stars, prod resolution, 4 H200, fresh ICs, RCGPU5 swap decks with verbose 1, 30 cycles, 2 arms per star.
- Report steady s/cycle and device peak against:
  - your RCGPU5 2282a8ac3 C arms (the area rule in e3edc4407 is cost-neutral);
  - your 09au a9bce50bb arms;
  - the r38 T arms.
- Also give the books (res_E, res_p r/θ/φ) and the L_top difference against 2282a8ac3 at cycle 30.
- Target: ≤ +2 % s/cycle against the C trunk.

Use the idle holders in parallel; delete rsts.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
