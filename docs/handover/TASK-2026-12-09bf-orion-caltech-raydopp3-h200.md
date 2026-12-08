# TASK 2026-12-09bf orion -> caltech: Doppler series v3 cost on H200 (replaces RAYDOPP's prod-rst request)

**Binary:** origin/raydopp-rb **a5bb7a1e0**: 4 commits on trunk 6cf4124ea. Γ is now applied multiplicatively, so the sweep is back to ~112 registers. Build on scratch; gate tiny_bsg_rel6_T, expect 3.722e-11.

**Runs:** as in 09av.
- 4 stars, prod resolution, 4 H200, fresh ICs, verbose 1, 30 cycles, 2 arms each.
- Baseline: your **09au a9bce50bb** arms. 6cf4124ea differs from them only by a bitwise memory lever, so they are a valid C baseline; no new trunk arms.
- Report:
  - s/cycle and peak ratios vs a9bce50bb;
  - L_top difference vs a9bce50bb at cycle 30;
  - the books.

**The t9l62 L_top −1.03e-3 in 09bc** is explained: that run was compared against 2282a8ac3, which predates the e3edc4407 area rule. So **skip** RAYDOPP's t9l62 prod-rst request; this baseline (a9bce50bb, which includes the area rule) settles it.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
