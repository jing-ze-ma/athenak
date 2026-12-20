# ray_local: local-frame rays with angular advection (the fallback's rays, default off)

`rad_vet/ray_local = true` (3-D spherical polar, periodic theta/phi walls): the rays of the
fallback scheme, with `ray_book_local` ([RAY_BOOK.md](RAY_BOOK.md), section 2).  Its keys:
`ray_local_mu` (0, 1, 2, 3: the mu read; the fallback names 3), `ray_local_cons`,
`ray_local_ring`, `ray_local_table` (the feet tabulated per theta row, the same bits),
`ray_local_jout` (output: the rays' raw J, K, H in vet_cell).  The kernel's lanes run along phi
(map k).  Not with `ray_jiang_lean` (FATAL).

## Angle grid (126 directions)
Directions are stored as components in each cell's own frame (e_r, e_theta, e_phi).
- 16 rings in mu = n.e_r at the Gauss-Lobatto-Legendre nodes, so mu = +1 and -1 (exact radial
  streaming) are directions.
- Directions per ring, pole to equator: 1, 4, 6, 8, 10, 10, 12, 12; then the mirror image below.
- Azimuth: psi = atan2(n.e_phi, n.e_theta) at (k + 1/2) 2 pi / N_r.
- Weight of a direction: its ring's GLL weight / (2 N_r).
- 1, n and nn are integrated exactly (the set's moment check verifies this).
- Every ring count is even, so psi -> -psi, pi - psi and psi + pi are permutations of the set.
  A product grid of 126 directions must have an odd azimuth count, which breaks the theta mirror.
- d = 0..62 are outward and 63..125 inward, so each pass covers one contiguous range.

## Angular advection (semi-Lagrangian)
- The ray of local direction d at a cell is the straight line along n (Cartesian at the cell).
  Its foot, chord and own-cell part are today's (ScRayChord).
- The line's direction at the foot, in the foot's own frame, is (alpha', psi'). This turn over the
  segment is exact: the mu part (dmu/ds = (1 - mu^2)/r) and the cot(theta)/azimuth part, both senses.
- At each of the foot's 4 lateral cells, that cell's light is interpolated in angle at
  (alpha', psi'). The 4 values are then combined bilinearly in space.
- A 3-point Lagrange fit in psi on each ring, then across 3 rings in alpha. Across a pole
  it uses the ring at psi + pi. Each 1-D fit is clipped to its two bracketing values, so it is
  monotone, non-negative and exact for constants.
- Why not flux form (Jiang, Stone & Davis 2014): its theta/phi terms couple directions inside a
  cell in both senses. The semi-Lagrangian form reads only values that are final when read.

- `ray_local_cons` (with `ray_local_mu=3`; read only when named, false; with ray_book_local
  true unless named, RAY_BOOK.md 2): the foot's read keeps
  each donor's light (r^2 |mu| dmu dpsi through the shell). Two parts:
  - psi (ScLocGrid::RingC): a ring's light over the reader's psi cell carried to the foot.
    The light is linear in psi within each node's cell, with central slopes. Node values are
    taken as cell means and the result is taken back to a point value, a shift of
    f''(4h^2 - 1)/24 (h is the reader cell's half width in node cells). The result stays
    within the values it touches. The point read (Ring) took a ring's nodes unevenly between
    rings of different counts: light taken/given per donor was 0.6-1.2. With RingC it is
    0.95-1.05 (numpy replica on geo's sp wedge). Second order on smooth light.
  - mu, ray_book_local only: an outward turned reader whose ring's mu cell straddles mu_t
    takes the cell's part above mu_t (the image of the foot's near-tangent outward light)
    from the foot, at that part's centre, and the turned part along its own line. Without it, that light
    is never read: donor rings 6/7 gave 0-0.53 in shells 3-4 of geo's wedge. The books carry
    cell means, so their reader takes its whole cell. Plain ray_local carries a point value
    per node, the light along the node's own line, and that line turns. There the split would
    make the reader a cell mean centred off the node, by a share that changes with dr: order
    1 (order_space_mid plain 2.01 -> 1.65).
  - The key's kernels are their own template instantiations, so with the key off the kernels
    are the code before it.

## Fit to the shell sweep
- mu only increases along a line. So inward rays, and turned rays (foot on their own shell), read
  only the inward rings of shell i+1 or of their own shell. The fit is one-sided at mu -> 0-.
- Outward rays read all directions of shell i-1, which are final by then. No iteration.
- One kernel per shell and pass.
- Kept from today:
  - the top inflow and the inner face;
  - the segment (ScSegFinish, with the corner rule at material edges);
  - ray_slope and the time-dependent step;
  - a moving gas's Gamma along the line's Cartesian n.
- Walls: a periodic seam needs no direction map in the local frame (identity maps).
- Halo: dense per-shell exchange of all directions.

## Closure
- J, K and H+- come straight from the local components.
- C1 and Gamma use the cell's Cartesian n.
- RayFaceSums: on an r face the cell's own frame is exact. On a lateral face, the upwind cell's
  I_d is taken in the face basis (a rotation of dtheta/2); momentum is projected as today.
- ThickI and the bath half sums use the local components directly.

## Several MeshBlocks along x1, lateral layers
- The sweep runs level by level (inward pass top-down, outward bottom-up); each launch takes
  only its level's blocks (vgd_loc_lvm). A level's first shell reads its foot corners from its
  x1 ghost shell, handed on by ScX1Hand (all 126 directions, the band exchanged).
- Each block's first swept shell is its own (vgd_lcv, ScLocSolve::Lc): the cut on level 0,
  none above. The tables (feet, mu weights) are per block or per x1 level.
- Bitwise the same as one MeshBlock along x1 (geo_x1_sp: 2 and 4 along x1, 4 ranks).
- layer_f: across a 2:1 interface the ghost shell comes through ScX1Layer (a finer level takes
  its coarse cell's light, a coarser one the mean of its 2 x 2 children, each in its own cell's
  frame: an O(dtheta) smear of the angles there). geo_layer_sp: rows per layer and ranks
  bitwise.

## Refused (FATAL)
- poles, stretched theta
- mirror or vacuum theta walls
- layer_f1 (an x1 factor)
- reflecting x1 faces
- a rotating set; ray_book without ray_book_local
- vet_gd_gl_nmu, vet_gd_geo or vet_gd_theta_wall named in the deck

Restart files written by today's (Cartesian-frame) rays do not apply: start fresh.
