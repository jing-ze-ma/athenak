# ray_book: every ray's light booked in the cells and through the faces it crosses

`rad_vet/ray_book` (false, read only when named).  The E rows with the rays' own flux factors then
have E = J as their steady solution; half ranges above 1 are a known flux (the rest), and the
books' source enters the E rows at the faces' weight.  `face_in` is off with it.

- **Cartesian slab:** the slab's books (`rays/sc_book.cpp`), one rank, no layers.
- **Spherical polar:** with `ray_local` and `ray_book_local` (the fallback ray scheme): the books
  in ray_local's frame (`rays/sc_book_loc.inc`, the passes `sc_book_loc_drv.inc`, several
  MeshBlocks along x1 and 2:1 layers `sc_book_loc_x1.cpp`; the shells' gas, folds and sums
  `sc_book_sph.cpp`, `.hpp`).  3-D wedges with periodic walls and uniform theta.  Without
  ray_local and ray_book_local, `ray_book` on a curved mesh stops the run (the global books,
  whose stems walked the plain sweep's shells, were removed).  The cubed sphere is not covered.

## 1. The books

- **Amounts.** A ray's light times its facet's area (the table's). What the table gives a reader is booked as
  leaving the donor's side and as entering the reader's: one number, equal sums to round-off.
- **Volumes.** The lengths times areas of the stems in a cell add up to g V, g within about 20 % of 1. The rays
  take chi/g, and J is the booked light over g V. Then in - out = chi V (S - J) holds exactly. g is made
  once per table and kind of shell (the radii over the centre's alike), with unit light.
- **Source.** S is linear in r inside a cell, from the face value (`ScCellFaceS`, as `ray_slope`) to the centre.
  The cell's J is S plus the mean of I - S, so the E row keeps its own emission.
- **Time.** One implicit step at the centre (ScTdK), as today. E = J holds for steady light.
- **Integers.** The books are 64-bit integers in a unit made once per sweep. The result does not depend on
  threads, blocks or ranks (test `geo_book_sp`: bitwise).

What the moment side takes:

- J and the six one-sided face fluxes over J from the books, in `face_in`'s slots. No new restart state.
- D, K+-, H and C1 from the light at the centres, over its own J.
- The face sums of the momentum rows (`RayFaceSums`) as before.
- Half ranges above 1 are held to 1 and the rest is a known flux.

## 2. ray_book_local

**Keys** (read only when named): `ray_book_local` (with `ray_local`, `ray_book`).  Its candidate
set, true unless named once `ray_local` and `ray_book_local` are named
(RadiationVet::BookLocalDefaults, one startup line): `ray_book_local_jown` (the books' J by
labels from the pieces in each reader's own shell), `ray_book_face_f` (a thin cell's x1 F the
area mean of its two x1 faces' fluxes), `ray_local_cons` (with `ray_local_mu = 3`: the foot's
light conserved per donor), `ray_book_local_tlab` (each piece's label recorded in the walk table)
and `ray_local_ring` (the band ring for ray_local's intensities).  Each default is added to the
deck, so the parameter dump and a restart file name it.  The walk table (each shell's walks
recorded once per set and cut) and the readers' feet and walk kernels are always on.

**How a ray is booked:** the feet take the corners' light (ScLocSolve::Corners),
book each share as BKS_S at its corner and its way to the foot's cell; the walk follows the line from
the foot to the reader's centre with exact crossings (cones, half planes, the face spheres; the centre
sphere a split), books J by each piece's label (the set direction nearest the piece's own in its cell's
frame) and each side crossed out of the cell left; givers book - their light as BKS_S; the pass's last
shells walk their light out of the mesh.  Weights w |mu| sin(theta); volume factors and per-label
coverage from unit-light passes, phi-free (a phi-free volume for the labels' coverage: layout bits).

**2:1 layers (rays/sc_book_loc_x1.cpp).** A reader's x1 ghost shell across an
interface is in the reader's own lateral grid: its gas from LayerBV, its light from ScX1Layer. So the walk is
the one used without layers, and the 4 <-> 1 mapping is all in the fold:
- `ScBkX1FoldLay` first folds the ghost plane laterally inside its own level (ScBkFold of slot 2; its halo
  rows are then zeroed). Its interior rows then cross through LayerBV's kCC plan, each int64 as two exact
  Reals of 32 bits.
- A coarser receiver adds the sum of each cell's 2 x 2 children. Its x2 low/high face takes only the
  children with even/odd j, and x3 the same by k; a face between two children belongs to neither side.
- A finer receiver takes an exact integer share of its coarse cell: quarters for J, x1 faces and the other
  volume slots; halves for a face, given only to the children on it. Unit passes treat every slot as a
  volume slot.
- Every book is moved and none is made, so the sums over the mesh are exact on any layout.
- The units: every level books with add.sc x LayF(lv)^2 (`BkLAreaF`), i.e. in the finest layer's ray area.
  ScBkClose's global dx2 dx3 then holds on every layer, and vf stays ~1.
- `ScBkX1VfLay`: a fine ghost takes its coarse cell's factors and a coarse one the mean of its children
  (vgd_bkvdf by rows, phi-free). The halo of those ghost shells comes from ScHaloCs.
- ScBkLists takes each row's own lateral grid (N2/f, N3/f).
- The layered flag is `pm->layered`, not the rank-local `vgd_x1lay`: the lateral fold and the exchange
  involve every rank.
- Gate: geo_layer_sp with the books (1 vs 4 ranks and a restart bitwise, MeshBlocks of half the lateral
  cells at round-off).

**Gates (12-19):** with the candidate set (`ray_local`, `ray_local_mu = 3`, `ray_local_table`,
`ray_local_map = k`, `ray_book`, `ray_slope`, `ray_book_local` and the five defaults):
geo_exact_sp (uniform 0, E_vac 0.024, F_vac 0.0034), star_face_light 0.0097, star_book_prod,
geo_book_sp, geo_clump_sp, geo_x1_sp (1 block against 2 and 4 along x1, 4 ranks, a restart)
pass; restart_sp and dt_retry bitwise.  geo_wall_sp (ratio 0.949, L1 0.105) and geo_shadow_spw
(L1_lateral) fail: ray_local's foot.
