# Two closures for comparison: M1 and flux-limited diffusion

`<rad_vet>/closure = vet | m1 | fld`, default `vet`. The scheme of this code takes the Eddington
tensor from lines of light (`vet`). `m1` and `fld` replace that one step by the two closures in
common use, and leave the rest as it is: grid, gas solver, opacities, time scheme, linear solver,
boundaries, books and restarts. They exist so that the three can be compared one to one. They are
not meant for production, and no deck of a star names them.

A key of the rays means nothing with them. In a deck or on the command line it stops the run; in a
restart file it is left aside with a NOTE. So a `vet` run can be continued with either closure:
`-r file.rst rad_vet/closure=fld`. A star relaxed with `vet` is not in balance for the others: give
each closure its own start as well, and show both.

Code: `src/rad_vet/closure/rad_vet_closure_local.{hpp,cpp}`.

## When not to use them

- For a production run, or as a cheaper `vet`: M1 costs more than `vet`, diffusion about the same.
- M1 where beams from several sides cross, or for a front of light that crosses many cells a step.
- Diffusion where light is shadowed, or for the push on the gas above a corrugated surface.
- Diffusion where the momentum or $L_z$ of gas and light together must be conserved.
- Either one from a state relaxed with `vet`, unless the change that follows is what is wanted.

## Which frame

The solver evolves $E$ and $\mathbf F$ of the lab frame, and its tensor $D = P/E$ is the lab's.
Below, $f = \mathbf F/(cE)$ and an index 0 marks the frame of the gas, $\beta = \mathbf v/c$.

- **M1** states that a frame exists in which the light is isotropic. That is a relation of the whole
  tensor $T$, so it has the same form in every frame: lab $f$ in, lab $D$ out. A test checks it: $D$
  boosted to the gas is the $D$ of the boosted $f$, to round-off, for $\beta$ up to .9.
- **Diffusion** holds in the frame of the gas only. $\mathbf F_0$ and $P_0$ are made from $E_0$, and
  the lab's $D$ and $E_0/E$ follow by the full Lorentz transform.

The exchange of energy and momentum with the gas is the scheme's own, with $E_0$ and $\mathbf F_0$.

## M1

Levermore (1984); González, Audit & Huynh (2007); Skinner & Ostriker (2013).

$$D = \frac{1-\chi}{2} I + \frac{3\chi - 1}{2}\,\mathbf n\mathbf n,\qquad
\chi = \frac{3 + 4f^2}{5 + 2\sqrt{4 - 3f^2}},\qquad \mathbf n = \mathbf f/|f| .$$

**Faces.** The rows of $E$ and $\mathbf F$ are those of `vet`. Where light streams, a face takes from
each side the half of the light that crosses it. The lines are replaced by the light that $f$
implies, isotropic in its own frame, whose half ranges are known in closed form:

$$h^+ + h^- = \mathbf f\cdot\mathbf n,\qquad k^+ + k^- = D\cdot\mathbf n .$$

The weight $w$ of this streaming share is that of `vet` (`closure_w_c0`, `closure_w_c1`), by
$|f_0|$ of the gas frame. The second measure of `vet`, the mean $|I - S|$ over the lines, does not
exist here; in its place stands $e^{-\tau}$ of the cell's own depth. No correction by optical depth
is added to a flux.

**The light at a face** is that of $E$ and $\mathbf F$ there, not at the centre of the cell. Both go
linearly through a cell along each of its axes, with van Albada's mean of the differences to its two
sides (none at an extremum and beside a boundary). With the values at the centre a face where light
streams would diffuse $E$ by $c\,dx/4$, first order in the cell size.

**The flux row.** An upwind face takes $w (k^+ - k^-) E$ of the cell's own light out of its row of
$\mathbf F$. At $c\,dt \gg dx$ this is a small difference of large numbers, so the row takes it by the
present $\mathbf F$, at the rate at which $(k^+ - k^-)$ grows with $f$ (the larger of its secant and
its slope). At the solution of a step the row is unchanged by this.

## Flux-limited diffusion

Levermore & Pomraning (1981). No equation for $\mathbf F$:

$$\mathbf F_0 = -\frac{c\lambda}{\chi}\nabla E_0,\qquad \lambda = \frac{1}{R}
\left(\coth R - \frac1R\right),\qquad R = \frac{|\nabla E_0|}{\chi E_0},$$

$$P_0/E_0 = \frac{1-\chi_E}{2} I + \frac{3\chi_E - 1}{2}\,\mathbf n\mathbf n,\qquad
\chi_E = \lambda + \lambda^2R^2,\qquad \mathbf n = \nabla E_0/|\nabla E_0| .$$

**Faces.** The diffusive flux is a central difference of $E_0$, implicit, with the opacity `vet`
gives a face and the limiter of the face's own full gradient. There is nothing to take upwind in it.
What the gas carries, $\mathbf v E + \mathbf v\cdot P$, goes with the gas's own mass flux, as in
`vet`. The cell's $\mathbf F$ is this advected part plus the mean of its faces' $\mathbf F_0$, and the
push on the gas is $\chi\mathbf F_0/c = -\lambda\nabla E_0$ by the same numbers.

**The gradient is that of the gas's frame.** Along $\mathbf v$ it is not the lab's at one time:

$$\nabla_0 E_0 = \nabla E_0 + \gamma^2\beta\,\Bigl(\frac{\partial E_0}{c\,\partial t}
+ \beta\cdot\nabla E_0\Bigr) .$$

The second part is of order $\beta^2$. It is in $R$, in the flux and in the push, by the rate of the
present solve. Without it a pulse in gas at $.3\,c$ spreads 3 % too slowly. The drag of gas that moves
at an angle to the faces is that of `vet`, in the faces' and in the cells' $\mathbf F_0$.

**The free path has a ceiling.** In vacuum $1/\chi$ is infinite and the central difference has no
finite coefficient. No light flies farther in the mesh than its longest side ($x_1$ on spherical
meshes), so $1/\chi$ is at most that length. It is a length of the problem: neither the time step nor
the cell size enters a steady flux.

**Open ends.** The outflow is the half range of the limiter's own light for a gradient along the
face's normal, per $E$ at the end (below).

**Walls with a given flux.** The flux is the lab's. The cell beside it takes
$F_0 = F - (\mathbf v + D\cdot\mathbf v)_n E_f$ from it, since its own $\mathbf F$ has what the gas
carries already.

## The light at an end of the mesh

Both closures know $E$ as the mean of a cell. The end of the mesh lies half a cell farther, and the
end cells of a star are more than one deep. Between the two the light falls by the flux it carries in
the frame of the gas, which moves with $a = \mathbf n\cdot(\mathbf v + D\cdot\mathbf v)/c$ out through
the end:

$$\frac{d(D_n E)}{d\ell} = -\chi\Bigl(\frac Fc - aE\Bigr)\ \Rightarrow\
E_f = b E - t\,\frac Fc,\qquad z = \frac{a\tau}{D_n},\quad b = \frac{2z}{1 - e^{-2z}},\quad
t = \frac{\tau}{D_n}\,\frac{b - 1}{z},$$

with $\tau$ the depth of the half cell and $F$ the flux out ($b = 1$, $t = \tau/D_n$ in gas at rest;
$D_n = \lambda E_0/E$ for diffusion). An open end lets $F/c = h E_f - q$ out, $h$ the half range and
$q$ the light that comes in, so per $E$ of the cell $h b/(1 + h t)$. A wall presses with $D_n E_f$.

## Solving for it

Both closures depend on the $E$ (and $\mathbf F$) that they help to find. Each pass of the solve
renews them, and the next pass reads the combination of the last ones that leaves the least change
(Anderson's mixing, as in the start of a star), only the last two where the change has grown. (With
the last one alone a cell can swing for ever: its flux sets the streaming share of its faces, and that
share, steep in $|f_0|$, lowers the flux again.) A pass is judged
by its change divided by one less its ratio to the last change, i.e. by what is still to come,
against the tolerance of `vet`. The light at the faces of M1 is a correction to upwind faces of
first order, made at the start of a stage and twice from the iterate, which makes it second order.

A cell's row of $\mathbf F$ in M1 reads its neighbours' $\mathbf f$ of the last pass, so by itself a
pass moves a change of direction by about one cell. The share of a cell's light that streams in from
each neighbour is known, and with it the change that a pass has found is carried on along the light
before the next pass. At the solution there is no change to carry, so the solution is the same. A
solve that does not settle at the common pass limit fails, and the step is taken again at half the
size.

## The numbers

An evolved hot star of 35 solar masses with convection, 80 steps from one restart file of `vet`,
means over shells, relative to `vet` ($E_0$: energy density; push: $\chi\mathbf F_0/c$):

| $\tau$ | .01 | .1 | .3 | .8 | 3 | 10 | 100 |
|---|---|---|---|---|---|---|---|
| diffusion, $E_0$ | 1.09 | .98 | .95 | .96 | .98 | .99 | 1.00 |
| diffusion, push | .84 | .84 | .96 | .98 | .99 | 1.00 | 1.00 |
| M1, $E_0$ | .91 | .97 | .99 | .99 | .99 | 1.00 | 1.00 |
| M1, push | .93 | .93 | .90 | .93 | .99 | 1.00 | 1.00 |

The same star without convection, 1650 steps, each closure from its own balance (M1's start with a
pass limit of 4000): the gas stays below 5 km/s with all three, and the luminosity leaves as it enters
to within 1e-6.

| | `vet` | M1 | diffusion |
|---|---|---|---|
| passes a solve, that star | 3.4 | 15 | 5.7 |
| time of a step, that star, one GPU | 1 | 1.4 | 1.1 |
| shadow of a dense clump, mean error against the exact solution | .7 % | 3.9 % | 33 % |
| order in time and in space, moving wave | 2 | 2 | 2 |
| radiation shock, mean error of $\rho$ and $T$ | .4, .6 % | .4, .5 % | .3, .5 % |

An explicit HLL scheme for M1 has 4.3 % in the same shadow. Light at rest in a gas that moves at
.001, .1 and .45 of the speed of light stays as it is to round-off with both closures; at half the
speed of light the code stops any gas.

## What must not be claimed

- **M1 and fronts: the limit of what it can run.** The passes of a solve grow with the number of
  cells that a front of light crosses in clear gas in one step. The first step of a dark box lit from
  one side, $c\,dt = 4\times10^4\,dx$, takes 84, 146 and 267 passes with 32, 64 and 128 cells (165,
  255 and 527 without the carrying above). With 512 cells it does not settle in 3000. Past the pass
  limit, 200, the step is cut.
  - It runs well where the light has settled, or the gas is opaque: a star from its own balance,
    pulses, shocks, gas in motion.
  - It runs slowly, at cut steps, where light finds its way through clear gas around moving clumps, as
    in a wind driven by light.
  - It does not run a large clear box lit from the dark at the steps of the gas.

  Light switched on at the edge of a dark box overshoots while it settles, more so at large steps.
- **M1's cost.** $D$ and the half ranges depend on $\mathbf F$, and the solve takes them from the
  last pass. Their derivative by $\mathbf F$ would couple the $\mathbf F$ of neighbouring cells,
  which the solver removes cell by cell to be left with one equation for $E$. So the direction of
  light settles by passes, several times those of `vet`. In clear gas some solves at $c\,dt/dx$
  above 2 reach the pass limit, and the step is cut.
- **M1's own start of a star** has no bound on the time step, and its first two solves take more
  passes than the common limit. With the limit it is left out of balance, and the gas of the deep
  layers moves for long. Give the start `newton_maxit = 4000`; the steps that follow need few passes.
- **M1 merges beams.** Two beams that cross become one along their mean direction. **Diffusion fills
  shadows** and knows no direction of light at all. Both are properties of the closures, and the
  tests show them as they are.
- **M1's push where a cell is .1 to 1 deep.** The face's flux is right, the cell's $\mathbf F$, which
  pushes the gas, is a little too small. That part is the cells', not the closure's: 3 % at
  $\tau \sim 1$ of a hot star with 380 cells in radius, .3 % with 760.
- **Diffusion drops** $\partial\mathbf F_0/\partial t$ and the acceleration of the frame. Light then
  has no inertia, and a change is felt at once everywhere within the ceiling of the free path. Light
  that starts at rest in moving gas is carried by it from the first step on, without the energy
  $\sim \frac43\beta^2 E$ that the gas spends on setting it in motion. The
  push on the gas is that of $\mathbf F_0$ alone: the momentum $\mathbf v/c^2$ times the net heat
  exchanged with light, which `vet` and M1 book, is left out, since no equation of $\mathbf F$ takes
  the other half.
- **Diffusion sends light around dense gas.** $\mathbf F_0$ follows $\nabla E_0$, so dense clumps
  near a corrugated surface get too little of it.
- **Diffusion does not close the momentum book.** The push $-\lambda\nabla E_0$ is not the
  divergence of its own $P_0$ where $\lambda$ varies. Energy and mass are conserved to round-off,
  the momentum and the $L_z$ of gas and light together are not. The test `p_ledger` does not
  apply to it: with no equation of $\mathbf F$, the light's momentum $\mathbf F/c^2$ that the test
  books jumps while a start settles, and nothing in the closure can balance it.
- **The last cells before an open end** (`end_moving`: a slab 4 deep, cells of 1/8). The closures'
  own equations, solved to the end, miss the exact light there: M1 by up to 4.6 %, diffusion by 3 to
  29 %, by what is taken for its half range at the surface, which its equation does not give. With 32
  cells the code has M1 13 % and diffusion 4 % off; M1 nears its own answer slowly with more cells.
- **Round-off and symmetry in M1.** The slopes of the light at the faces are held from a pass before
  the last one, where nearly empty cells are not settled yet. On a round star at rest up to 1.6e-3 of
  the outward flux goes sideways in single cells, 6e-5 in the mean.
- **Diffusion's push has the noise of the solve.** It is the gradient of $E_0$, with no equation of its
  own that would damp what the solve leaves in $E$: up to 5e-5 of the outward flux goes sideways on a
  round shell, 6e-8 with `newton_conv_max` at 1e-11.
- **Diffusion on the cubed sphere** pushes a round star sideways by the grid's error: .065 % of the
  radial push with 8 cells a panel side, .016 % with 16.

## References

- C. D. Levermore & G. C. Pomraning (1981), ApJ 248, 321.
- C. D. Levermore (1984), J. Quant. Spectrosc. Radiat. Transfer 31, 149.
- M. González, E. Audit & P. Huynh (2007), A&A 464, 429.
- M. A. Skinner & E. C. Ostriker (2013), ApJS 206, 21.
