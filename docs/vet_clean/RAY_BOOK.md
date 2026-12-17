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
