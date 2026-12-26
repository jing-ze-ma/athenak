# The rays: shared straight lines through the whole mesh

The Eddington tensor and the light through the cell faces come from one method on every mesh:
straight lines that cross the whole mesh and that all cells share (long characteristics). Each line
is walked once in each direction, and every cell and face takes its light from the lines that cross
it. Code: `src/rad_vet/closure/rays/sc_trk*`. Keys: [KEYS.md](KEYS.md), Rays. Settings for each kind of
star: [STARS.md](STARS.md), section 6.

## The lines

- **Spherical polar and cubed sphere.** A line is given by its closest distance to the centre, its
  azimuth and its place on the sphere. Two groups:
  - lines from the base: `ray_trk_nc` rings in angle times `ray_trk_npsi` azimuths start from every
    base cell (12 x 8 = 96 unless named; 192 for a red supergiant);
  - lines that miss the base, tangent to a shell above it. `ray_trk_ang` (0.3 rad) is the spacing of
    their families and azimuths. Up to somewhat beyond the star's edge the families lie half of that
    apart. Far out, where no cell gives a line tangent to its shell a light of .0125, they lie one
    `ray_trk_ang` apart. This starts where the star's limb stands higher above a cell's horizon than
    the widest directions of such a family reach, one `ray_trk_ang` in mu: 1.05 times the edge's
    radius at 0.3, 1.02 at 0.2. No key.
- **Cartesian.** Every cell of the bottom x1 face starts the same set: Gauss-Legendre angles to x1
  times azimuths. An open side sends no light in unless a bath or a beam is set there.
  On a mesh of one cell along x3 the azimuths start in the plane of the mesh, where a beam points; with no
  open x1 end they start half a step off it, because a line along x1 alone would come back to its own
  place for ever and never meet a body beside it.
- **Weights.** Uniform, isotropic light is exact in every cell and through every face. A line's
  length in a cell is scaled so that the crossings add up to the cell's true volume.
- **Symmetry.** The mesh maps onto itself by steps in phi (spherical polar), by the 24 rotations of the
  cube (cubed sphere) or by shifts along x2 and x3 (Cartesian). A line is held once and walked for
  all its images together, which is what makes the walk fast on a GPU.
- **Walls.** A line goes on through a periodic wall, turns back at a mirror, and ends at an open side.
- **Layers** (2:1 in the lateral cells). Lines start once for each cell of the finest layer they meet.
  The coarse side of a face takes the sum of its fine faces, so no light is lost there.

## Along a line

- Within a cell the source S is linear between the places where the line enters and leaves. At a face,
  an edge or a corner all cells that touch there use one value of S, from the cells' own values weighted by
  1/(optical depth of the half cell). S is therefore continuous along a line and never negative.
- Between two cell centres the optical depth is that of the two half cells with the opacity
  interpolated in between. Only opacity values enter, no derivative of the opacity.
- Moving gas: each cell emits and absorbs with its own velocity, extinction chi gamma (1 - n.b)
  and source S/(gamma (1 - n.b))^4, b = v/c.
- Scattered light: S holds the moments' own E, so the lines need no iteration for scattering
  ([SCHEME.md](SCHEME.md), section 1).

## What a cell and a face take

- A cell: J, H and the pressure tensor, the volume mean over its crossings. J is the one whose energy row
  closes exactly with the lines' face fluxes, so E = J solves the steady energy equation.
- A face: the light out of each side, summed over the lines that cross it. The face's flux is the
  difference of the two.
- The rows of a shell see different lines, so even on a round star the sums differ a little from row
  to row. The same lines also walk the star of the shells' mean gas, and what differs between the rows there is
  taken off every cell. A round star then has exactly the same light in every column.

## Light in flight

With stored light (`ray_trk_old = 3`, the default) the lines solve
(1/c) dI/dt + n.grad I = chi (S - I), second order in time (BDF2 from the last two steps). A step makes

    light now = steady light of the present gas + what it lags behind

The lag is what a line holds between steps. It is kept as a mean and a slope over stretches of the
line, whose length follows the way that light travels in a step (at most a share of the radius there), which
needs far less memory than one value per crossing. It is exactly 0 where nothing changes. A retried step takes the same lag again.
In a closed box (periodic or reflecting ends) with c dt longer than the opaque bodies in it, a stretch runs through
a body and loses some of the light beside it, and E remembers that: the stored light is good to a few % in E there.
`ray_trk_hold` < 1 shortens the stretches, for more memory. One body, c dt = 5 of its diameters = the box: E off by
up to 4.2 % with 1, 1.4 % with 0.5, 0.6 % with 0.25 and 0.13 % with 0.125.
Ahead of a light front the two terms cancel, and their difference would be the round-off of the steady
light. A stretch whose light is less than half its steady light therefore holds the light itself, and there the
light now is the sum of what came in, what the gas gave and what was there: nothing is subtracted, so it is
never below 0. When the stretches change with the time step, one that covers old ones of both kinds again
takes the smaller of the two; the steady light between them is walked once more from the past state's cells.

A step needs the light of the last two. `ray_trk_past = 0` (default, and in all star decks) walks each of them on its
own. With k > 0 one walk does for the newer, and the change since the older is kept as k parts a stretch: 5 to 8 % less
time a step, a larger error. Prices and errors are in [STARS.md](STARS.md), section 6.

**Periodic and reflecting x1 ends.** What leaves one end has to enter again. At a periodic end it comes
between the lines of its direction, and the lines beside it share it by its place. Only the whole light, steady plus
lag, must be the same on both sides, so all of it enters in the steady part and the lag enters as 0. That is one
unknown number for each line and direction. The lines are walked, the entering light is set from what
came out, and the second walk ends it where light is spent on its way through the box, in the step or in the gas
(the same to `solver_tol`, or to the round-off of the lines' floats). Else one walk with more light at every
end tells which share of the entering light comes out again, the rounds of the box are summed on the ends
alone, without a walk, and one or two walks more end it: four or five in all, however often light crosses the
box in a step. The entering light belongs to
the state of a step: the next step starts from it, and the restart file holds it. A steady start
between periodic ends in empty gas has no answer (nothing sets how much light is there): the log then has a
`CLEAN WARNING`. Start such a box with `rays_td_init = local`, which needs no such search.

`ray_trk_old = 0` (steady light) drops the lag. The moment equations keep dE/dt and dF/dt. Not for light
fronts such as a shock breakout.

## Where the lines are walked

- **Deep inside** the closure is the diffusion limit, and no line is walked there. `ray_cut_err` (1e-4)
  sets how far down the lines go: the error left in K/J, rms over a shell
  ([SCHEME.md](SCHEME.md), section 1).
- **Far outside**, in shells so empty that light does not feel the shared values of S, the lines are
  walked with each cell's own S. The same number, `ray_cut_err`, decides. This makes a star with
  a deep empty atmosphere (t9l62) much cheaper.

## Several GPUs

Every rank holds the source of the whole mesh and walks its own share of the lines from end to end. No light is
handed from one MeshBlock to the next. At the end the ranks add up their sums. The
result is the same bit for bit for any MeshBlock layout on the same number of ranks; another number of ranks
changes it by round-off, unless `ray_trk_leaves` is named (below). The price: the source of the whole mesh has to fit on each GPU, and the sums are
added up over all ranks at every build.

`ray_trk_leaves = 0` (default) is one sum a GPU, on any number of GPUs. A step of m35 (24 MeshBlocks, stored
light) takes .800, .527 and .403 s on 4, 8 and 12 H200, and t9l62 on 4 H200 needs 127 GB a card in place of
139 with 8 leaves. After 18 steps of an evolved t9l62, 4 against 8 GPUs: L_top differs by 1.5e-12; the cells'
E, relative to their shell's rms, by 5e-9 rms and 7e-6 at most (the solver stops at its own tolerance, 1e-8,
and so amplifies the round-off); gas held at the density floor by up to 9e-3 in its internal energy. A round
star's sideways flow grows from round-off, so its convection cells come out as other ones.

`ray_trk_leaves = 8` (or another power of two) gives the same bits on every number of GPUs up to it, for tests
and comparisons: the lines are summed in 8 fixed runs, added as a tree. With more ranks than that the run takes
the next power of two that suffices, says so in the log and writes it into its restart files; the results then
differ by round-off from those with 8. With named leaves take 4, 8, 16 .. GPUs: only then do the GPUs of a node
add their sums before anything crosses the network: .817, .527 and .561 s on 4, 8 and 12 (16 leaves; .769 with
64), so 12 are slower than 8.

## Restart

The restart file holds the lag of the last two steps, by line, and the state of the gas it belongs to. Any
number of ranks reads it back. With periodic or reflecting x1 ends it also holds the light that enters there.
A restarted run goes on bit for bit on the same number of ranks, by round-off on another one (bit for bit
there too with `ray_trk_leaves` named). A file written before
`ray_trk_ang` had its default, without the key, starts without stored light, with a NOTE in the log.

## Known limits

- Light beside a sharp opaque edge or behind a clump one or two cells wide depends on how few lines cross it.
  The tests list what is missed (`known` rows of `tests/vet_clean/ref/references.json`, and
  [its README](../../tests/vet_clean/README.md)).
- **t9l62 with stored light has no room for a smaller time step on four 143 GB cards.** A shorter step needs finer
  stretches for the light in flight, so more memory. When dt falls (half the usual step is enough) the
  run stops with `Cuda memory space failed to allocate ... (label="trk_lag")`. A step that is retried keeps its
  stretches, so it should need no more memory; a retry on t9l62 itself has not been run. What to do: more GPUs, or steady light (`ray_trk_old = 0`). A cure is being worked on
  (stretches of constant length).
- Memory of each star: [STARS.md](STARS.md), section 6.
