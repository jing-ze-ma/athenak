# ray-chord-ool: x1 face carry experiments (12-18), all keyed, default off, not shipped

Setup: geo_clump_sp n16, ray_slope on (production), fd2.py (clump x1 face fluxes against an
exact trace at the face centres; front cells' moment E over the rays' J).

| key | clump outer / inner face flux over exact (tau 0.5 / 2 / 20) | front E/J | geo_exact F_vac sp / spf |
|---|---|---|---|
| today (ray_slope) | 1.13 / 1.38, 1.14 / 1.32, 1.16 / 1.25 | 1.25 / 1.28 / 1.38 | 0.0036 / 0.0059 |
| ray_carry_foot (cf5 f79b2e209) | 0.98 / 1.09, 1.02 / 1.12, 1.05 / 1.11 | 1.13 / 1.21 / 1.32 | 0.048 / 0.062 FAIL |
| ray_carry_sweep (766d7a1d3) | 0.78 / 0.68, 0.71 / 0.61, 0.71 / 0.56 | 0.87 / 0.84 / 0.87 | 0.121 / 0.126 FAIL |

- ray_carry_foot: RayCarry starts from the donor's light blended with its j, k neighbours toward
  the carry's foot (first ghost layers, high side added: RayIntensity::hjk). Fixes most of the
  clump-face excess, but a second lateral reconstruction next to the sweep's own breaks the
  vacuum sphere (not the one-cell clamp: dropping long carries still fails). H200 m35mms +13 %
  (cln_gd_fs), cf5 hoists the per-cell work.
- ray_carry_sweep: RayCarry's f is the downstream reader's own segment face value (ScSegLine
  ifc). Equal to the carry in 1-D (star_face_light 0.00165), but the reader's chord crosses its
  x1 face plane displaced sideways, often inside a neighbouring column's face: the light is
  booked on the wrong face (same cause as the rejected ray_carry_trace, 9dbaebbe6). A consistent
  form books each crossing on the face it actually crosses = ray_book's per-face books.
- ray_chord (the walk): out of production (USER 12-18), GPU cost ~3.4x the step on m35mms.
