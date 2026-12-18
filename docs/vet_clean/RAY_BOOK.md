# ray_book: every ray's light booked in the cells and through the faces it crosses

`rad_vet/ray_book` (false, read only when named), with `rad_vet/ray_book_rest`. The E rows with the rays' own
flux factors then have E = J as their steady solution. `face_in` is off with it.

Files: `rays/sc_book.cpp` (Cartesian slab), `rays/sc_book_sph.cpp`, `.hpp` (spherical polar).

**Works on:** Cartesian slabs on one rank without layers; spherical-polar wedges with periodic walls, uniform
theta, one MeshBlock along x1, any blocks and ranks across. **Stops on:** several MeshBlocks along x1 and
2:1 layers (bsg), poles, mirror and vacuum theta walls, stretched theta, 2-D axisymmetry. The cubed sphere
is not covered.

## 1. The way of the light

Between the centres of two shells a ray shifts by (s2, s3) cells. The donor's light goes h = round(s/2) whole
cells through its own shell (its stem) to the face between the shells. The reader takes its share there by
the overlap table. It then goes h whole cells through the reader's shell to the centre. The rest of the
shift, about one cell, crosses the sides of cells on the face without gas, half of it along either axis first.

| form | cells walked per ray and shell, four stars |
|---|---|
| full (every part on its own) | 110-146 |
| merged (the first version) | 26-30 |
| this one | 7-9 |

## 2. Spherical polar

- **Amounts.** A ray's light times its facet's area (the table's). What the table gives a reader is booked as
  leaving the donor's side and as entering the reader's: one number, equal sums to round-off.
- **Volumes.** The lengths times areas of the stems in a cell add up to g V, g within about 20 % of 1. The rays
  take chi/g, and J is the booked light over g V. Then in - out = chi V (S - J) holds exactly. g is made
  once per table and kind of shell (the radii over the centre's alike), with unit light.
- **The rest of the way** lies in the upper of the two shells in both passes, so a ray and its reverse cross the
  same faces. Inward light crosses down at the reader's stem; outward light crosses up at the donor's stem's
  end. All shares of a reader end in the same cell, so their ways are summed along each row and column before
  they are booked.
- **Source.** S is linear in r inside a cell, from the face value (`ScCellFaceS`, as `ray_slope`) to the centre.
  The cell's J is S plus the mean of I - S, so the E row keeps its own emission.
- **First shell of a pass.** The general kernel gives the light at the centre; the books take the light at the
  face from it. Rays that turn in the first outward shell are not conservative there. That is harmless
  where the ray cut lies in thick gas, and wrong by tens of per cent in the first shell around a hollow core.
- **Time.** One implicit step at the centre (ScTdK), as today. E = J holds for steady light.
- **Integers.** The books are 64-bit integers in a unit made once per sweep. The result does not depend on
  threads, blocks or ranks (test `geo_book_sp`: bitwise).

## 3. Walls that turn the directions

The wall's map (`vet_gd_wall_flux`) keeps the light at the wall, not that of each cell by the areas of its
readers. The balance of the wall rows was off by 1 % on a 16-cell wedge, and E by up to 30 % there. So
(`ScBkWall`) the outward light that a cell sends through such a wall takes the factor with which all that its
rays gave is taken. A donor's ray that crosses such a wall does not walk: its half chord stays in its own cell,
so that given and taken light meet in the same cell. The readers' stems walk.

## 4. What the moment side takes

- J and the six one-sided face fluxes over J from the books, in `face_in`'s slots. No new restart state.
- D, K+-, H and C1 from the light at the centres, over its own J.
- The face sums of the momentum rows (`RayFaceSums`) as before.
- `ray_book_rest`: half ranges above 1 are held to 1 and the rest is a known flux.

## 5. Next: several MeshBlocks along x1 and 2:1 layers (bsg) - design, not built

**Blocks along x1.** A level's first shell reads its donors from the x1 ghost shell, which `ScX1Hand` /
`ScOvHand` fill from the block above (inward) or below (outward), on this rank or another.
- **Donors' light at the stem's end.** The ghost donors are treated like the band's `sent` donors: their stem is
  walked again from the ghost's light with the ghost shell's gas (vgd_cs holds the x1 ghost shells) and its
  radii. That gives the same bits as the owner's own walk.
- **Books of the ghost shell.** The donors' own stems are booked by their owner (`ScBkGive` in its level's
  sweep). The reader side books into the ghost shell: inward light crosses down at the reader's start (the x1
  book), and the rest of the way lies in the upper shell, which is the ghost. So these books go to a ghost
  plane, and one x1 fold per level boundary and pass sends them to the owner block. Each fold is one message
  of 9 integers per lateral cell; the walls' ledger travels with it.
- **Order.** A level's last shell may not be closed (`ScBkClose`) before the next level's first shell has read it
  and the fold has arrived. Closing it one step later is enough, because the passes run level by level.
- **Volume factors** need nothing new: the kinds of shell come from the global radii.

**2:1 layers.** Here the overlap table's interface donors (`T.nl`, children z of `ScOvNb`) apply.
- **Where the rest of the way runs.** As now, in the upper shell's grid. A fine cell's index there is the
  coarse one's times two (or over two), so donor end E and reader start B are mapped into that grid. Example,
  inward from the coarse middle layer to a fine one below: the rest runs in coarse cells from E to B/2, and the
  x1 book is the coarse cell's low face. Outward from fine to coarse: the x1 book is at the fine donor's stem
  end (`ScBkGive`), and the rest runs in the coarse upper shell from E/2 to B.
- **The solver's 2:1 interface faces (`cln_lay`).** I have to check which one-sided slot they read:
  - the coarse cell's own slot, holding the sum over its four fine faces;
  - or the four fine cells' slots.
  A one-sided book is always made in the cell the light leaves, so both sides are available.
- **Turned rays in the fine shell below a coarse one** come from the table as now.

**Poles:** not planned (no star has them).

**Tests:**
- geo_book on an x1-split sp mesh: bitwise against one block, 1 and 4 ranks, a restart.
- clump and graze on a layered wedge.
- bsg's deck: steady start and a few steps, E/J and its warnings.

## 6. The cells' J (12-18): estimator (b), its known failure, the first-flight split (design, held)

The books' J is a track-length estimate.  One volume factor a cell (vf, the weighted mean
of the directions' coverage) biases it wherever the light depends on the direction,
because the directions cover a cell unevenly (0.5 to 1.7 of its volume for oblique ones):
-3.5 .. +10 % cell by cell in geo_exact_sp's vacuum test, +2 % on the shell means, while
the light at the cell centres is exact to 0.3 %.

Default since 18562dad1 (USER 12-18), estimator (b):
- ray_book_vd 2: J = sum_d w_d <I>_d / W, each direction over its own coverage v_d, in
  every shell.
- Beyond a turning theta wall a stem books into the band's image cells; folded to the
  owner that light is the owner's mapped direction e, not the walker's d.  Both the
  setup's coverage and the per-direction factor go through the wall map (rd.Reads)
  there (6e61991b5); without it the wall rows were 10-20 % off.
- ray_book_jc 2: J minus the books' own error on the centre's light,
  sum_d w_d I_d (v_d / vf - 1), where a shell is not by direction (none with vd 2).
- Gates (epl, athena_z1 md5 f8f0dd239177): geo_clump_sp L1_off 0.073 / 0.071 / 0.068 /
  0.065 (best of all variants); star_face_light dF_on 0.00279 (today 0.0017);
  geo_wall_sp over 1.65, ratio 1.03, L1 0.107; geo_exact_sp uniform_E 0.0047 (the wall
  factor), E_vac 0.049, F_vac 0.08.

Known failure: geo_exact_sp vacuum, first shell E +4.9 %, F +8 % (bulk +2 %).  Cause:
lit-cone edge aliasing.  The inner sphere's light fills a sharp cone of half-angle
arcsin(R_in / r); for the ~10 directions at its edge a cell's paths mix its own ray with
its neighbours' (lit and unlit), e.g. centre 0.037 against path mean 0.341.  The errors
cancel in some cells, not in others.  Not a radial weighting error (the steep lit
directions average exactly 1.000).  Irrelevant where the inner boundary lies in
optically thick gas (t9 and the massive stars: the uncollided light dies within the
first cells).  Tried and rejected: one volume factor (the bias above), the blend with the
centre's J by 1 - exp(-tau) (a chosen form; 135ddfdea, ray_book_jc 1), J from the x1
faces' crossing rays (ray_book_jc 3 trial, not committed: grazing directions never cross
x1 faces, J off by 17-90 % for any weight ap / |mu|^p).

The first-flight split (design, HELD by the USER 12-18, not built):
1. Each ray carries its uncollided part a_u = I_b exp(-tau) beside a, outward only, from
   the emitting inner face, in per-shell plane buffers like ip / tr (n x lateral cells a
   shell), propagated by the same remap weights and the walks' transmission factors
   (S = 0).
2. J_u of a cell = I_b sum_d Omega_d,cone T_d: Omega_d,cone the exact solid-angle overlap
   of direction d's quadrature cell with the cone arcsin(R_in / r), averaged over the
   cell's radial extent (geometry, once at setup, only where a_u reaches); T_d = a_u / I_b
   of the ray, for an edge direction whose own ray misses the sphere from the nearest
   direction wholly inside the cone.
3. The books carry only a - a_u (smooth in angle, nothing to alias); J = J_u + J_books.
Exact in vacuum; uniform and thick fields unchanged (a_u -> 0); the walls' gain
untouched.  Cost: one more value per donor in Foot / Read and per stem in Give (~10-20 %
of their traffic), a second light value per record in the gathers.
