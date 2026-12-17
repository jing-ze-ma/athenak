# ray_book on spherical polar: design (not implemented)

Aim: every ray's light is booked in the cells and through the faces that it crosses, so that the E
rows, with the rays' own flux factors, have E = J as their steady solution.

## 1. Three forms of the booking

Between the centres of two shells a ray shifts by (s2, s3) cells. Whole moves are walked, the rest
of the shift is the conservative remap that the sweep uses today.

| form | whole moves | the rest | cells walked per ray and shell |
|---|---|---|---|
| full | by every part, 4 orders | in the parts | 110-146 |
| merged (sc_book.cpp) | floor(s/2) by donor and by reader | up to 8 parts, each through its own cells | 26-30 |
| **lean** | h = round(s/2) by donor and by reader | one remap of at most 1 cell on the face between the shells | about 2 + s2 + s3 = 7-9 |

lean: a donor's light goes from its cell's centre through h whole cells of its own shell to the face
between the shells. The readers take it there by today's overlap table. The reader's light then
goes through h whole cells of its shell to the reader's centre. The path is symmetric about the
face, so the scheme is second order.

## 2. Spherical polar

- **Amounts.** Light of ray (cell c, direction d) is A I w_d with A = r_i^2 a_cd, a_cd the table's
  facet area on the unit sphere. A table entry's amount is what the table gives the reader, so one
  number leaves the donor's side and enters the reader's. The table keeps the light of a shell and
  direction to round-off.
- **Moves.** Donor and reader each make h from their own geometry (the ray from the cell's centre to
  the next shell). They need not agree: the rest between the two ends is taken entry by entry
  from the cell indices, half in either shell, both orders. Any h conserves.
- **Volumes.** The lengths times areas that direction d leaves in a cell do not add up to the cell's
  volume V where h changes between neighbours. G_d(c) is their sum over V, made once per table. The
  walk takes chi/G_d and J_d is the booked light over G_d V. Then in - out = chi V (S - J_d) for
  each direction exactly, and uniform light stays uniform.
- **Uniform light has no flux.** Rays d and -d walk the same cells with the same amounts, if the
  stems' order is defined from the cell's centre. The set (7 x 18, staggered) holds -d for every d.
- **Turned rays.** Half of the turned chord belongs to the inward donor, half to the outward
  reader, with the two pieces of gas of today's sweep (own shell, shell below).
- **First outward shell (ray cut, inner face).** The light that enters through the face is booked
  as x1 flux of the cell where the stem enters; only the reader's stem is walked. Below the cut
  nothing changes.

## 3. Source inside a segment (ray_slope)

Each cell walked has S linear in r from the face value to the centre value. The face value comes from
sc_segment.hpp, made once per cell and face. The cell's J is S_c + (booked integral of I - S)/(G V),
so the E row's own emission chi V S_c stays and the balance stays exact.
Open: VetSegFace limits the opaque cell's slope with S_u - I_u, which depends on the direction. Either
this limiter is evaluated with the donor's own light at the start of its stem, or the cell's mean over
the directions is used. The first keeps the routine as it is and is the plan.

## 4. Time term

As in the Cartesian version: the donor gives its half with the light that it sends, at most that
light; the reader takes the rest on arrival. E = J is exact for steady light only.

## 5. What the moment side takes

- J (booked) and the 6 one-sided face fluxes over J: the slots of face_in (CLN_NFI), which the star
  decks already hold and which the restart file already carries. face_in is off with ray_book.
- D, K+-, H and C1 from the centres' light as today (ClosureFromSc). They do not enter the E row.
- ray_book_rest: half ranges held to 1, the rest carried as known flux.
- The side face sums and their ghost layers (RayFaceSums, cln_gdgl) are not needed.

## 6. Sums that do not depend on the layout

Different rays add to the same cell. The sums are 64-bit integers, in units of a power of two made
once per sweep from the largest S and entering light of each shell. Integer sums do not depend on the
order, the threads, the blocks or the ranks. Resolution: about 1e-17 of the shell's largest light.

## 7. Halo, walls, layers, float rays

- **Light.** Per shell the exchange sends the light at the stem's end instead of the centre's light:
  the same size, the same lists.
- **Books.** Stems reach into the band (half as deep as the table's reads). The band's integer sums (7 per
  cell, no directions) go back to their owners and are added. They travel with the next shell's
  light, so there are no more messages, and no shell's band has to be kept (t9: 0.5 GB otherwise).
- **Walls.** A stem goes on beyond a periodic wall with its own direction; the band cell's books
  go to the image cell. The directions are mapped only where the table reads the light
  (vet_gd_wall_flux): its donor sums hold to 1e-11 on the four stars. Vacuum and mirror walls end or
  reflect the stem at the face.
- **Layers (bsg).** A stem stays inside its shell, so inside one lateral grid. Between a fine and a
  coarse shell the rest is walked on the donors' grid and crosses the x1 face of the reader's entry cell.
- **Float rays.** The stored light stays float; the books are made in double before they become
  integers.
- **Restart.** No new state. G_d and the unit of the sums are made again.

## 8. Memory for t9 per block of 535 x 128 x 128

| | size |
|---|---|
| books of two shells, 7 integers per cell with the band | < 10 MB |
| the stems' moves (one integer per ray, two shells) | 17 MB |
| the light at the stems' ends, halo | as today's ring |
| G_d: one shell ratio above the head (logarithmic grid) | 8 MB (float) |
| J and 6 face fluxes | 0 beside face_in |

bsg has uniform dr in each layer, so G_d is needed per shell: about 2 MB per shell and block.
