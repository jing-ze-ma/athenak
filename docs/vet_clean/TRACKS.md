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
    their families and azimuths.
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
handed from one MeshBlock to the next. At the end the ranks add up their sums, in an order that does not
depend on the number of ranks, so the result is the same bit for bit on any number of ranks and for
any MeshBlock layout. The price: the source of the whole mesh has to fit on each GPU, and the sums are
added up over all ranks at every build.

## Restart

The restart file holds the lag of the last two steps, by line, and the state of the gas it belongs to. Any
number of ranks reads it back, and a restarted run goes on bit for bit. With periodic or reflecting
x1 ends it also holds the light that enters there. A file written before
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
