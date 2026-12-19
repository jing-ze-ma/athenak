# ray_local on the cubed sphere and the Cartesian slab (branch ray-local-gen)

## What is there
- **Cartesian:** `rad_vet/ray_local = true` keeps today's slab sweep.
  - Only the set changes: the 126 GLL rings, with poles at +-x1 (`vgd_locset`, `vgd_locf = 3`).
  - The frame is the global one, so the line never turns. The result is bitwise today's slab kernel run with that set.
- **Cubed sphere** (`rays/sc_loc_cs.cpp`, `rays/sc_loc_frame.hpp`):
  - **Frame:** each cell's panel frame (e_r, e_a, e_b). e_a is the panel axis a orthonormalised against r_hat (`ScLocCsFrame`). The owner panel of every band position is held in `vgd_lcp`.
  - **Foot:** the cs point stencil `ScCsStencil`.
  - **Angle read:** each stencil cell is read in its own panel's frame, evaluated at the foot (`ScLocTurn`). This makes the seam's turn part of the angle read: there are no wall or seam direction maps.
  - **Halo:** the dense band, all 126 directions per shell.
  - **x1 levels:** several x1 levels via `ScX1Hand`.
  - **Kept from sp:** `ray_local_mu` 1-3 and the cone ring (`ScLocMuTable`, which is per x1 level) and `ray_local_map = k`.
  - **Closure:** every place that reads a cell's light takes it in that cell's frame (`lcs` branches). At a face, each side's light is taken in its own frame.
- **Diagnostics:**
  - `ray_local_frame = global` (cs): the same rings and the same point foot, but fixed in the global frame. It separates the frame's effect from the foot's.
  - Output `vet_rayj`: the curved rays' J (`cln_s` `CLN_JR`).

## What cs local books (a256d99f30cd700f1's walker) would need
- **CsGeo crossings.** The walker gets a Cartesian n and a crossing callback. On cs the callback has to find the faces a straight line crosses in each panel's gnomonic chart. Lateral faces are the great circles xi = const and eta = const of the line's panel. At a seam the walk continues in the neighbour panel's chart, at the same point and direction. The unfold tables `vgd_cscm` and `vgd_csnb` give the neighbour's cell.
- **Panel frames.** A booked share is light of a Cartesian n. A cell stores and reads it at its local components in its own panel frame, `ScLocCsFrame(lp(m, k, j), r_hat)`; the crossing point's own frame is not used. Sources and sums go through `ScLocToCart` and `ScLocTurn`, as `sc_loc_cs.cpp` does.
- **Seams are the identity.** The panel frames are defined on both sides of a seam, and the directions are per cell. So a seam needs no direction map; only the chart changes.
- **Halo, layout, x1 levels.** Book across seams through the dense band (`ScCsHalo`, all directions). Keep the key off same-bits. The layout gates are geo_bits_cs and geo_ranks_cs.

## Gates (obs CPU; H200 via gateq for g5)
- **cs, today -> local:**
  - geo_exact_cs: E_spread 0.467 -> 0.046. With mu 3 it passes: E_vac 0.024, F_vac 0.003.
  - geo_wall_cs: E_max 4.15 -> 1.74, and 0.75 with mu 3.
  - geo_shadow_cs: no better. The point foot and the E row limit it. The rays' J shade with the frame alone, global -> local, is radial 2.37 -> 2.14 and lateral 1.84 -> 1.71.
  - geo_bits_cs and geo_ranks_cs pass, with and without mu 3.
- **cart:** today's slab with the GLL set; geo_bits_cart passes.
