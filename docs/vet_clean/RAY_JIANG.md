# ray_jiang_lean: Jiang's ray on the plain sweep (the production ray scheme)

`rad_vet/ray_jiang_lean` is on by default on a 3-D spherical-polar mesh with rays and no
`ray_local` (unnamed: the startup line says `default`; ScInit turns it off where its needs, a
periodic theta and phi wedge without poles, do not hold, with one line).  Name it `false` for the
global-direction rays.  A restart file's rays carry their frame (global or local) in the header;
a run in the other frame stops (FATAL), and so does a run with this scheme from a file without the
tag (an older code's: its light may be of global directions).  `ray_rst_light = drop` starts the
rays without the file's light.

Files, by role: `rays/sc_jlx.hpp` (the math: the foot mix Mix / At / G, Cmu, the maps);
`rays/sc_jlx_map.hpp` (the geometry traits: the cubed sphere's panel coefficient and seam turn
ScJlxCoefCs / ScJlxTurnCs / ScJlxRings, the spherical-polar wedge, pole chart and stretched-theta
traits); `rays/sc_jlx_mu.hpp` (the limb's cone split ScJlxConeSplit, ScJlxAtMu);
`rays/sc_jlx_rec.hpp` (ScJlxRec, the angular reconstruction); `rays/sc_jlx.cpp` (ScJlxMake and
the built-once angular tables ScJlxTables; the map, limb and turn rows are made in
ScLocMuTable, `sc_loc_sweep.cpp`); `rays/sc_jlx_halo.hpp` (the exact halo's marks);
`params/rad_vet_params_closure.cpp` (the one block of lean's keys and defaults, every
geometry).  The geometry kernels that call them: `sc_sph_sweep_body.inc` (the wedge;
ScSweepPol for the full sphere), `sc_overlap_sweep.cpp` (vet_foot_shell), `sc_cs_shell.inc`
(the cubed sphere), and the slab sweep on a Cartesian mesh.  The band, halo and closure are
the plain sweep's.

## 1. The ray

- **Directions.** The 126 GLL directions (16 rings in mu, 1-12 nodes in psi) are held at their
  local index in each cell's frame (e_r, e_theta, e_phi): `vgd_dir` stores their local
  components (mu, mu_theta, mu_phi, w); a reader's Cartesian n is its own cell's.
- **Foot.** The straight chord back to the upwind shell (a turned ray: its own shell, the
  mirror direction mu -> -mu, final after the inward pass).  The light at the foot is the
  bilinear read of the same index d at the foot's four corners.
- **Curvature.** Jiang's (2021) first-order upwind angular flux, taken explicitly at the foot:
  I_foot' = (1 - Cc) I_d,foot + sc ds Gain(neighbours at the foot), C = Loss ds, Cc = min(C, 1),
  sc = 1/C where C > 1.  Loss per length A_d = amu/r + g |cot theta|/r; the gain from the next
  ring toward mu = -1 (overlapping psi cells) and the upwind psi node (the tables of
  ScJlxTables, made once).  The gain is read at the foot's nearest corner only.
- **The mu term** by the exact vacuum map r^2 (1 - mu^2) = r_u^2 (1 - mu'^2): the share of the
  ring's mu cell that the map sends below the ring (ScLocMuTable's weights), not the upwind
  rate a_mu ds (F_vac 0.020 -> 0.0027 on geo_exact_sp, no cost).
- **Segment.** The plain sweep's (ScSegFinish), with the foot light above.

## 2. Keys

| key | meaning | default |
|---|---|---|
| `ray_jiang_lean` | the scheme (above) | true on 3-D spherical polar with rays, no `ray_local` |
| `ray_jiang_lean_limb` | the core's limb mu_c = sqrt(1 - x1min^2/r^2) as a known edge in the ring that straddles it: the first outward shell's limb ring split into lit and turned parts (ScJlxConeSplit), and in the mu map that ring as two levels.  The map's part acts only while the rays start at the mesh's inner face (no ray cut, `ray_cut_now` = 0): above a cut the gas hides that face, no ray carries its light, and the rule took 3 to 4 % of the flux of t9 and m35 in the empty gas | true (E_vac 0.069 -> 0.026 on geo_exact_sp) |
| `ray_jiang_lean_turn` | a ring cut by the turning mu mu_t = sqrt(1 - r_u^2/r^2) keeps the exact map above mu_t and takes the turned part from the mirror at the foot | true (limb and turn: +3.0 % s/step on m35mms) |
| `ray_jiang_lean_walk` | 2, 3, 4: ScSegFinish's chord walk through the cells the chord crosses, in the shells whose stencils hold a material edge and in the general kernel (3: turned rays keep the segment; 4: turned rays walk their own column) | 0 |
| `ray_jiang_lean_walk_sel` | with the walk, only readers whose cell differs from a foot corner by more than the corner rule's ratio walk | false |
| `ray_jiang_lean_wrap` | a back chord that leaves the periodic theta wedge continues in the image with the same (r, theta, phi) components | false |
| (removed) `ray_jiang_lean_mu`, `_g`, `_lb` | the mu map, the gain at the nearest corner and vet_foot_shell's launch bound are always on (named at those values: accepted) | |

The effective set is one startup line (`<rad_vet>/ray_jiang_lean set (default|named): ...`).

## 3. Gates (CPU epl unless noted)

Passed: geo_exact_sp uniform (exact), geo_bits_sp, geo_ranks_sp, geo_x1_sp, geo_layer_sp,
star_book_prod, star_face_light, order_space_mid (E 1.91, F 2.09), order_time_loc,
order_steady_loc (2, 2), restart_sp and dt_retry (bitwise), the star budget (round-off).
Open: geo_wall_sp (L1 0.21, pile
2.8), geo_shadow_spw (L1_lateral 0.28), geo_clump_sp (E_off 0.92 / 0.88 / 0.88 / 1.14).

## 4. Cost (4 H200, steady_n = 2, 20 steps; s/step, peak GB)

| star | global rays | ray_jiang_lean |
|---|---|---|
| m35mms | 0.656 / 35.4 | 0.627 / 33.5 |
| t9l62 | 2.162 / 105.0 | 1.887 / 100.0 |
| bsg | 0.533 / 29.8 | 0.467 / 25.2 |
| m35zams | 0.274 / 13.9 | 0.254 / 12.8 |
