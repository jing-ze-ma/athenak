# The VET radiation scheme: method and properties

This page describes the default grey radiation scheme for implicit transport (keys:
[Keys](KEYS.md)). It stays at the level of the method and its properties. The tests named below
are those of the test suite (see [Tests](../../tests/vet_clean/README.md) for the decks and the
exact criteria).

## 1. The method in brief

One time step: the hydrodynamics is explicit, the radiation and its exchange with the gas are implicit in two
stages. A step whose stage fails is done again with one implicit solve, and a step that still fails is taken
again at a smaller size. The step is drawn under Code map (section 7). Sections 3 to
6 explain four parts in more detail: layers of different resolution, the inner boundary, the
time-dependent rays, and the build with smaller rays.

### Features

- **Second order in time and space.** In time, the two finest pairs of the test ladders give
  1.9 or more, also with scattering and where the gas-radiation exchange is stiff. In space it is
  second order in optically thick gas; in thin gas the spacing of the lines sets the order, which may
  fall towards 1. One known limit in time, at some faces in thin gas, is described there
  too (section 2, Order of accuracy; worked examples in
  [Notebooks](../../tests/vet_clean/notebooks/README.md)). The implicit discrete-ordinates
  radiation of Athena++ (Jiang 2021) is, as that paper states, first order in time.
  What the order means: the error falls as a power of the cell size. With second order, 10 times
  finer cells make the error 100 times smaller; with first order only 10 times smaller. Put the
  other way: to make the error 10 times smaller, a second-order method needs cells about 3 times
  finer, a first-order one 10 times finer. In 3-D the cost grows as the fourth power of the
  resolution (three directions, and a time step that shrinks with the cell), so that is about 100
  times the cost against 10,000 times. The same holds for the time step: a code whose radiation is
  first order in time (backward Euler) needs much smaller steps for the same accuracy, or accepts a
  larger error at the same cost.
- **Many angles.** The Eddington tensor comes from straight lines of light through the whole mesh
  ([LC.md](LC.md)): 96 start from every base cell of a hot star's deck, 192 of a red supergiant's.
  Crossing beams pass through each other, and a clump leaves a sharp shadow; an M1 closure merges the beams,
  and flux-limited diffusion fills the shadow (tests `idort_beams`, `shadow`; [CLOSURES.md](CLOSURES.md)).
- **Two closures to compare with.** `closure = m1 | fld` puts M1 or flux-limited diffusion in the
  rays' place, with all else the same ([CLOSURES.md](CLOSURES.md)). For comparison only.
- **Speed.** 57 d of a blue supergiant (16.8 million cells) in 6.0 h on one node of 4 H200;
  48-96 times faster in wall time than the Athena++ CPU runs of the same three stars, which
  differ in hardware, angles and cells ([performance page](PERFORMANCE.md)). A step costs one ray
  build (these runs were made with an earlier ray method and two); the implicit solve took 53-73 % of a cycle, the rays 15-38
  %. Maps and
  movies of the runs: the Gallery page of the documentation site.
- **Iterations per step.** A step has two implicit stages. In the four finished star runs (an
  earlier version of the code, the same solver) a stage takes
  2.2-4.1 Newton passes on average (mostly 2 to 5), each one linear solve of 5.5-7.4 BiCGStab
  iterations on average, so 15-24 iterations per stage, plus the ray builds. No step had
  to be retried or redone (0 of 380,141 steps; from the solver's per-stage log lines).
- **Conservation and positivity.** Gas + radiation energy and mass are conserved to round-off,
  $L_z$ exactly on spherical polar and the cubed sphere; the radial momentum budget
  (Cartesian P on a Cartesian mesh) has no unphysical term but the thin share of the cell
  flux (its size in stars: section 2, Linear momentum) and the primitive recovery's
  floors (booked). Second order
  with local first-order fallbacks where positivity needs them, all counted (Positivity, below;
  section 2, Properties).

**Equations.** Two-moment grey radiation transport for the radiation energy
density $E$ and flux $\mathbf F$, in the mixed frame: lab-frame moments with
comoving-frame opacities. The exchange with the gas is zero for light at rest in the gas to
all orders in $\beta = v/c$ and for any direction of $\mathbf v$ (section 2, Moving media;
the β terms follow Ma et al. 2025, eqs. 56-57, Krumholz et al. 2007):

$$
\partial_t E + \nabla\!\cdot\mathbf F = -c\,G^0,\qquad
\partial_t \mathbf F + c^2\,\nabla\!\cdot(\mathsf D\,E) = -c^2\,\mathbf G ,
$$

where $G^0$ and $\mathbf G$ are the energy and momentum exchange with the gas
(absorption, emission, scattering). The gas receives exactly the opposite:
$\partial_t(\rho e_{\rm tot}) \mathrel{+}= c\,G^0$, $\partial_t(\rho\mathbf v) \mathrel{+}= \mathbf G$.
The gas EOS is gas-only (any AthenaK EOS, including tabulated ones); radiation pressure acts on
the gas only through $\mathbf G$. The scheme requires the full speed of light, $\hat c = c$.

**Closure: variable Eddington tensor from rays.** $\mathsf D = \mathsf K/J$ comes from a
formal solution of the grey transfer equation $\hat n\cdot\nabla I = \chi(S - I)$ along straight lines that
cross the whole mesh and that all cells share (long characteristics; [LC.md](LC.md)). One method
serves every mesh: spherical polar, cubed sphere and Cartesian. $S$ is continuous along a line and $I \ge 0$. The source
function is the state's own ($\epsilon\,aT^4 + (1-\epsilon)E$, or an absorption/scattering
split). In moving gas each ray sees the
mixed-frame extinction $\chi\Gamma$ and source $S\,\Gamma^{-4}$, with
$\Gamma = \gamma(1 - \hat n\cdot\boldsymbol\beta)$ of the cell's own
$\boldsymbol\beta = \mathbf v/c$ along the segment, and the scattered part of $S$ takes
the comoving $E_0 = \gamma^2[(1 + \boldsymbol\beta\cdot\mathsf D\boldsymbol\beta)E -
2\boldsymbol\beta\cdot\mathbf F/c]$, the moment equations' own (in opaque gas
$F \sim \beta cE$, so all parts of $E_0 - E$ are of one order). Light in opaque moving gas
is then isotropic in the gas's frame.
Besides $\mathsf D$, the rays give the
half-range fluxes (outgoing and incoming parts of the flux) and the rays' own flux through
each face, which the face fluxes use in optically thin regions.

**Time-dependent rays.** The lines keep from step to step what their light lags behind, and solve
$(1/c)\,\partial_t I + \hat n\cdot\nabla I = \chi(S - I)$, second order in time like the moments.
The lines are walked once per step, in the second implicit stage, from the light of the last two
steps, with the source of the stage's second pass; the first stage takes its closure from a line in time through the last two walks. A fresh
run starts from the steady light of its start state, a restart from the restart file. Details:
section 5.

**Where the rays start.** The lines are not walked through the whole star. On 3-D
spherical-polar and cubed-sphere meshes (always; a reflecting top counts as an open one)
every shell takes a share $s$ of its light from the rays and $1 - s$ from the diffusion limit, and
the walk starts at the ray cut, 10 optical depths and at least two shells below the lowest
shell with $s > 0$, so that nothing of the start itself reaches a shell with a share. For each shell, $R$ is the largest
$|\nabla S|/(\chi S)$ over all columns, how much the source changes over a mean free path, times
$1 - \tau/20$ in cells of optical depth $\tau$ (0 from 20 on: the flux of such cells is the thick
one anyway). Light carries it to other shells, so $E$ is the largest $R\,e^{-\tau}$ that reaches the
shell. The open top counts as $R = 1$, and so does an open bottom (one that a
bath shines through, or a dark one; not an imposed flux). Then $s = q^2$, $q = (1 - r^2/E^2)/(1 - r^2)$ between 0 and 1, with $r^2$ half the square of
`ray_cut_r` = 0.003: the error left in, of the order of $(1-s)E^2$, is at most `ray_cut_r`$^2$, and
from $E = 1$ on there are only rays. The shares follow the state in every walk without a jump, also
where a deep region with a steep source appears. (A shell that changed over at once left an error of
first order in time.)

With `ray_cut_err` $= e > 0$ (default $10^{-4}$) one evacuated plume cell does not hold the whole star's cut down. $R$ of a shell is
then the area mean $\langle R^4\rangle^{1/4}$ over its cells and $e^{-\tau}$ the area mean too. The diffusion limit's error
in $K/J$ from the slope of $S$ is at most $0.2R^2$ (measured with dense rays). At a maximum of
$S$ the slope is zero and the error is not: to second order in the free path and in $\beta = v/c$ the
light's $K_{ab}/J - \delta_{ab}/3$ is $\tfrac{2}{15}$ of the traceless part of

$$
M = \frac{\nabla\nabla S}{\chi^2 S} + 10\,\beta\beta - \tfrac52(\beta g + g\beta) -
\frac{2}{\chi}(\nabla\beta + \nabla\beta^T),\qquad g = \frac{\nabla S}{\chi S}
$$

(the time derivative of $S$ enters at third order only), so a cell's $R^2$ is the larger of the slope's and
$\tfrac23\max|M_{ab} - \delta_{ab}\,\mathrm{tr}M/3|$ ($\nabla\nabla S$ along the three axes), at most $10/3$ ($K/J = 1$
for $1/3$), which is also the open ends'. $r^2 = e/0.4$: the part left out, $0.2E^2(1 - s) < 0.4r^2$, stays below $e$
(rms of a shell).
Below the cut
the closure is the diffusion limit of each cell's own $E$ and $\mathbf F$ (the intensity
$J + 3\,\hat n\cdot\mathbf H$ in every direction), whose error there is at most of the order of the
square of that 0.3 %. Outward rays start at the lowest shell walked with the diffusion
intensity $S + \mu\,(-dS/d\tau)$; inward rays start at the top with no incoming radiation (or
a bath or a mirror where the boundary asks for one). On a periodic wedge a line that leaves
through one side goes on through the other. The cut is one shell index for the whole mesh, from one maximum
and one minimum per shell over all columns. Cartesian meshes have no cut. The settings are on [Keys](KEYS.md).

**Scattering without a scattering iteration.** Electron scattering enters twice. In the moment
equations it is part of the total extinction in the flux equation and, in the energy equation,
of the O(v/c) work of the radiation force on the gas (with the flux-mean opacity) and the
$O(\beta^2)$ terms; it exchanges no heat (grey, coherent and isotropic in the comoving frame). All
of this is linear in $E$ and $\mathbf F$ and solved implicitly with the rest, so the moments carry
the scattering exactly. In the rays' source function the scattering part needs the mean intensity $J$
(`vet_scatter`; absorption and scattering split as in Ma et al. 2026). $J$ is not iterated from the rays (a lambda iteration, which converges
very slowly where scattering dominates): it is taken from the moment solution, $J = E$ at the end
of the stage. The rays then give only the shape of the field, $\mathsf
D = \mathsf K/J$, which depends weakly on $S$; the moment system does the work of the iteration,
as in a variable-Eddington-tensor or synthetic-acceleration method. The steady start
repeats rays and moments to convergence; in a run the lines are walked once per step.

**Layout: cell moments, half-range face fluxes.** $E$ and the flux vector $\mathbf F$ live
at cell centres. Each face carries one energy flux, written in $E$; with the weight $w$ of
the kinetic share it is a blend of the two fluxes below. $w$ rises smoothly from 0 to 1 while a
measure $g$ of how far the light is from local grows from 0.3 to 0.6. $g$ is the larger of the flux
in the gas's frame, $|\mathbf H|/J$, and $\tfrac23\,\varepsilon\,\langle|I - S|\rangle/J$, where
$\varepsilon$ is the share of the light that the gas absorbs and emits anew or that leaves the cell
(`rad_vet_face_weights.hpp`, `ThinG`):

- $(1-w)$ times the telegraph flux: a compact diffusion / wave flux,
  $-(c/\chi_f)\,\partial_n(\mathsf D E)$ in the optically thick limit and the wave operator in
  the thin limit (no added dissipation needed), with the advective flux $\mathbf a E$ of
  radiation carried by the gas (the light of the cell it comes from, reconstructed as the gas's
  own mass is) and the face's flux of the last step as its memory, cut at $cE$
  (a known limit: see Order of accuracy, section 2);
- $w$ times a kinetic (upwind discrete-ordinates) flux from the rays' half ranges,
  $c\,(h^+ E_L + h^- E_R)$, which takes over where the field is anisotropic;
- lagged terms: the off-diagonal stress, and the half ranges tilted so that the kinetic share
  carries the rays' own flux through the face.

The face momentum flux has the same blend,
$\Pi_f = (1-w)\,(\omega_L\,\mathsf D_L E_L + \omega_R\,\mathsf D_R E_R) + w\,(k^+_L E_L + k^-_R E_R)$, one
value per face. The weights $\omega_L + \omega_R = 1$ interpolate the pressure linearly in optical depth
between the two centres; in clear gas they are 1/2 each. The share $w$ is completed so that $E = J$ gives
the momentum flux of the lines themselves. Each cell's $\mathbf F$ follows from its own backward-Euler (or stage) row,
$(\mathbf F - \mathbf F^n)/(c^2 h) + \nabla\cdot\Pi + \chi_T(\mathbf F - \mathbf a E)/c =
\boldsymbol\beta\,(\kappa_P\,aT^4 - \kappa_E E_0)/\gamma$, so the radiation momentum changes only by
face fluxes and the exchange with the gas (except the thin share, section 2). After the solve
each face keeps the energy flux that moved $E$.

**Time integration.** The scheme is second-order accurate in time. The hydrodynamics is
AthenaK's explicit two-stage integrator (`rk2`); the radiation and the gas-radiation exchange
are implicit, with a two-stage implicit Runge-Kutta method (Alexander's SDIRK2, the only tableau). The two
parts are coupled so that the whole step stays second order, also where the gas-radiation
exchange is stiff.

**Implicit stage solve.** In each stage the face energy flux is written in $E$ face by face,
which leaves a scalar system for $E$. It is solved by Newton passes: each pass is a
right-preconditioned BiCGStab with a line-relaxation multigrid preconditioner, followed by an
exact per-cell root for the gas temperature (any EOS; in the stage-2 solves
the secant chord replaces the tangent only where it is better by more than a derived round-off
bound, 16 eps of the terms of $e(T) - e(T_p)$), then each cell's flux vector from its own
row, which gives the gas momentum of the iterate (no face-flux solve). Convergence is measured in each cell's own energy budget of the stage, with the
tolerance tied to the step's time-error estimate.

**Positivity.** No linear scheme above first order keeps a solution positive for every step
(Godunov 1959). The scheme is therefore second order where nothing is near zero and falls back
to a first-order positive form only locally, where it is needed; every such event is counted
(the end-of-run `vet-positivity` line, the FOFC and backward-Euler counts). From first to last:

- hydrodynamics: first-order flux correction (`hydro/fofc`, `fofc_retest`;
  `hydro/hydro_fofc.cpp`): a trial update flags every cell where a floor or the velocity
  ceiling would act, and the faces of that cell take the first-order LLF flux.
  `dfloor_flux_limit` scales back the outflow of a nearly empty cell so that its density
  stays above the floor;
- radiation energy $E$: the implicit operator is an M-matrix wherever the smallest donor share
  suffices (every measured solve; not proven for every Eddington tensor), and Zalesak limiters on the explicit stage increment and on the
  written-back fluxes keep $E$ above `e_floor`;
- time: a failed implicit stage is redone with backward Euler (first order, L-stable), and a
  step that still fails is taken again with a smaller dt (`time/dt_retry`);
- last: floors, which take their energy from the cell's gas or radiation (the E floor,
  the gas positivity rule, `hydro/floor_pay = rad_column`) and are counted.

In the four finished star runs (an earlier version) no stage fell back and no step was redone or
retried; the only
backward-Euler step of each run was the first step of its fresh start. Every suite deck runs
with no floor raise, no energy created and no solver warning (except `floor_pay`, which raises
the gas temperature on purpose and pays it from the radiation).

**Well-balanced formulation.** For a hydrostatic envelope in radiative equilibrium, the
problem generator supplies the reference radiative acceleration of the initial state; the
well-balanced hydro already holds it, and the radiation hands the gas only the residual
force. A steady start relaxes the initial radiation to the scheme's own
discrete steady solution in the given gas.

## 2. Properties

Each property is stated as it holds with the production keys of the templates, with the
reason it holds, where it stops holding, and the test in `tests/vet_clean` that checks it.
"Exact" means to round-off.

| property | status |
|---|---|
| energy (gas + radiation) | exact; floors are paid from the radiation |
| mass | exact |
| angular momentum L_z | spherical polar and cubed sphere: exact with the L_z ledger (what the thin share and `flux_cone` change is booked there, not returned to the gas); Cartesian: not a scheme property |
| linear momentum | the radial budget (spherical polar, cubed sphere) and Cartesian P (Cartesian meshes): every change is a face flux or a named physical source (gravity, the geometric pressure term, the radiation's boundary stress and hoop term, the reference force the hydro's well-balanced background gives) except the thin share of the cell flux (its size in stars: below), the primitive recovery's floors, the floor-gas cap and `merge_lat_mom = rigid`; booked per step by class with `hydro/p_ledger`; Cartesian P is not a discrete invariant on spherical-polar / cubed-sphere meshes |
| positivity | density by construction; E by the implicit operator and Zalesak limiters, with counted backstops; gas internal energy not by construction (the step is redone, or the radiation pays) |
| well-balance | equilibrium envelopes stay at rest to below 1e-8 of the sound speed |
| order | time: >= 1.9 on the two finest pairs, also with scattering and where the gas-radiation exchange is stiff; one known limit at faces that share the diffusion flux and the rays' flux; space: >= 1.9 in optically thick gas, between 1 and 2 in thin gas |
| radiation-acoustic waves | phase speed and damping right in every trapping regime |
| diffusion limit | the right diffusion coefficient at any cell optical depth (asymptotic preserving) |
| moving media | radiation advected with the gas; comoving diffusion Galilean invariant |
| restart, dt retry | bitwise |
| reproducibility | bitwise across rank counts where `ray_lc_leaves` is named, else round-off; bitwise across tile layouts with the conditions below |
| CPU / GPU | agreement to round-off, not bitwise |
| no silent fallbacks | every change of method prints or stops the run |
| phi mirror symmetry | exact on 3-D spherical-polar wedges (mirror-paired walls) |
| meshes | Cartesian, spherical polar, cubed sphere; one implementation |

### Energy (gas + radiation): exact

$E$ is updated in flux form with one energy flux per face, shared by the two cells. The gas
takes exactly the energy the radiation gives up in each cell, including the kinetic energy of
the radiation force, and any later correction to $E$ is moved to the gas with the opposite
sign. The positivity limiters scale a face's flux on both sides at once. The density,
pressure and radiation floors take the energy they need from the radiation of the same cell
or its radial column (`<hydro>/floor_pay = rad_column`, the E floor).
With `floor_pay_skip = true` (production) the energy changed by the density floor and the
velocity ceiling is paid as well. The initial conversion's floors are paid before the t = 0 output.
With `<hydro>/floor_from_ekin` (general EOS) a fast cell pays its floor deficit from its own
r / theta kinetic energy instead (E kept, $L_z$ kept: the phi momentum is never scaled).
Under `<mhd>` every floor acts on E less |B|^2/2 and never changes the field.
Energy is created only when a column holds too little radiation to pay; each such event
prints a `CLEAN WARNING`.

Test: `conservation_sp`, `conservation_cs` (closed rotating shells, dE/E <= 1e-13; measured
about 1e-15), `thermal_eq`, and `floor_pay` (general EOS with a temperature floor that acts in
most cells every cycle, paid from the radiation: dE/E <= 1e-13 from t = 0; and with
`floor_from_ekin` and a velocity ceiling below the shell's speeds: dE, dM, dLz <= 1e-13).

### Mass: exact

The radiation solve never changes the density, so mass conservation is that of the hydro,
which is in flux form.
With `<hydro>/dfloor_flux_limit` the outflow of a nearly empty cell is scaled back so that its
density cannot fall below the floor, and both neighbours see the same scaled flux; the density
floor of the primitive-variable recovery stays as a backstop (counted in the event log). A face
whose outflow is scaled to zero is closed like a wall: it keeps only its normal momentum
(pressure) flux, so no momentum or energy diffuses through a face that carries no mass. With
`<hydro>/dfloor_flux_wall` (the star decks) that pressure is the free cell's own against a wall,
so gas held at the floor neither presses on the star below nor pulls at it. Under `<mhd>` only
the gas is limited or walled off: the field's stress and Poynting flux (the face's own electric
field times the tangential field) pass, as the field itself does by induction. The
held gas then also moves only as fast as its scaled flux: the cell's momentum, except its L_z
part, is scaled by the same factor at fixed total energy (the kinetic energy becomes heat).
Without this, gravity and pressure would keep accelerating gas whose work (carried by the mass
flux under `etotgrav`) never arrives, until its kinetic energy exceeds its energy. The removed
x1 momentum and the heat are printed at the end of the run. The
open stellar boundaries remove mass by design, and the history records it.

Test: `conservation_sp`, `conservation_cs` (dM/M <= 1e-13).

### Angular momentum $L_z$: exact on spherical polar and the cubed sphere

On a spherical-polar mesh the theta and phi rows of the cell flux take the r faces' momentum
fluxes in the form $(1/r^3)\,\partial_r(r^3\,\Pi)$ and the phi row the theta faces' in the form
$(1/\sin^2\theta)\,\partial_\theta(\sin^2\theta\,\Pi)$, so the azimuthal radiation stress
cancels between neighbouring cells. The $F_\phi$ change that a cell takes off its row in its
thin share, and the $L_z$ that flux_cone cuts (of the cell rows and of the stored state),
are not given back to the gas: the $L_z$ ledger below books them. On the cubed sphere the gas phi
momentum takes the faces'
absorption as its r and theta momentum; the $L_z$ it does not take is booked as the
radiation's.

Whatever $L_z$ the radiation step still changes goes into a ledger, stored in the restart
file. The history column `Lz_tot` is gas + radiation + ledger. Because the ledger books
exactly what the step changes, `Lz_tot` is constant by construction; the scheme's $L_z$
error is the growth of the ledger, i.e. the drift of gas + radiation alone (`dLz_gr` in the
test output).
The radiation's stress torque through the physical x1 faces is no error but a boundary flux,
as the gas's `Lz_hflx`: on 3-D spherical polar the azimuthal faces' transverse stress
telescopes to the x1 faces, and what crosses them is booked outside the ledger with its
stage weights (star_vet `Lz_rflx`, `<rad_vet>/lz_ledger_rbt` in the restart file), so that
d `Lz_tot`/dt = -(`Lz_hflx` + `Lz_rflx`).

Not recorded in the ledger: the momentum the floor-gas cap (`floorcap`), the density floor
with `dfloor_keep_velocity` and the velocity ceiling remove (the ceiling keeps $L_z$ with
`floor_from_ekin`; what it takes without it is in the `CLEAN FLOORMOM` phi component).

Test: `conservation_sp`, `conservation_cs` (drift of `Lz_tot` <= 1e-13, with `dLz_gr`
printed, not bounded: the thin share's $L_z$ is in it). `layer_lz` and `layer_sc6` bound
`dLz_gr`: 1e-13 where no face has a thin weight ($w = 0$), on spherical polar, on the cubed
sphere and across 2:1 faces; else 3 times the measured loss of the thin share, which is booked in
the ledger and never given back to the gas as a made-up rotation. In the t9, bsg and m35zams
stars the loss, extrapolated from 340 to 500 steps to a whole run, would be at most about 3 m/s
of spin if the gas above optical depth 1 took all of it.

### Linear momentum: the radial budget on sp / cs, Cartesian P on a Cartesian mesh

The radiation momentum lives in the cells. Each cell's flux vector comes from its own row
with the momentum fluxes of its faces, one value per face, so the radiation stress is in flux
form, and the gas receives exactly the exchange term the row gives up. Gravity and the open
boundaries change the momentum as physical sources. One scheme term is not exact: a
thin cell's flux takes the share $w$ of the rays' own flux (the thin share; on spherical shells and the cubed sphere, along the radius, of the mean of
its two faces' energy fluxes), whose radial momentum is printed on spherical polar and the cubed
sphere, signed and absolute (`HRFLUX thin share` lines, verbose >= 1). Its size in stars is
under "Known limit: the momentum of the thin share", below.

The momentum `dfloor_flux_limit` takes from held cells is booked in class `flr`, not handed to
the cells below: held gas is the floor's, its weight can be far above the pressure of the gas
under it, and a hand-over from cell to cell acts per step, not per time (no convergence in dt).
The rest of the class
is the floor-gas momentum the primitive recovery and the floor-gas cap remove (`floorcap`,
`dfloor_keep_velocity`, the velocity ceiling: class `flr`; 3e-18 of the gross sum per step
on the tiny BSG, where none of them acts), and with
`merge_lat_mom = rigid` the merged cells' average (`mrg`; the default `radial` keeps sum V m_r
of each group). Their sizes are printed (the `floorcap` line;
what the primitive recovery takes per step, signed, by cause: `CLEAN FLOORMOM`, test
`floor_momentum`). The total is booked by `hydro/p_ledger` (`CLEAN PLEDGER`, the `user.hst`
columns `Pr_*`): the exact sum of gas + radiation momentum (Cartesian P on a Cartesian mesh;
the radial P_r, gas m_r plus the x1 face momenta, on spherical polar and cubed sphere) is
taken at the operator boundaries of each stage and its change booked to the operator class
that made it: the hydro fluxes through the physical faces (`hflx`), the part of the flux
divergence that does not telescope (`ntel`), the coordinate, gravity and user sources with
the reference force the radiation withholds from the gas (`src`: with `force_reference`
the hydro's well-balanced background gives it), the radiation update with its write-back
(`rad`: the radiation's boundary stress and geometric terms, physical), the floors and the
floor-gas cap (`flr`), the average of the merged lateral cells (`mrg`) and the rest (`gap`).
The reference force is the write-back's own sum with the stage starts' shares (the
slopes' increments). The books close the step's change of P to round-off by construction;
the exactness statements are that `ntel`, `mrg` and `gap` are round-off (1e-16
of the gross sum per step on the sp and cs shells and the periodic box; `ntel` includes the
cubed-sphere seams), and in the periodic box `rad` too (no wall, no geometric term). Test `p_ledger`. The full Cartesian momentum of a star with a fixed central gravity is not
conserved (the point mass is not evolved) and is not tracked; on spherical-polar and
cubed-sphere meshes Cartesian momentum is not a discrete invariant (the momenta live in
local bases), so only $L_z$ and the radial budget are meaningful there.

Test: `momentum_box` (a periodic Cartesian box) reports the drift; `p_ledger` checks the
classes.

#### Known limit: the momentum of the thin share

What the form leaves out: with a thin share $0 < w < 1$ the cell's row is

$$F\,(q + \chi_T/c + w s_w) = q F^n - \mathrm{div}\,P + a E + w s_w T,\qquad
s_w = \frac{1}{(1-w)\,c\,dx},\quad q = \frac{1}{c^2 h}$$

($T$: the rays' own flux, $h$ the step): the full drag, and a pull towards $T$ at the rate at
which light crosses the cell. The pull is the momentum $w s_w (T - F)$ per volume and time that
gas and radiation together gain or lose. The energy is not touched. In opaque cells ($w = 0$) the
row is exact. With $w = 1$, $F = T$, and the momentum is what the row is then short of. (An
earlier form pulled at the rate $\chi_T/c + s_w$: its error grew with the cell's optical depth,
and in the red supergiant 2.9e-2 of $L/c$ came from opaque cells next to clear gas.)

Measured in evolved states of the five stars, 10 steps from a restart, by the optical depth of
each radial column from the top of the grid. Net and, in brackets, the sum of the absolute values,
over the momentum $L/c$ the light carries through the star per second:

| depth | bsg | m35 | m35zams | t9 | red supergiant |
|---|---|---|---|---|---|
| > 10 | 0 (0) | 5.1e-10 (5.1e-10) | 0 (0) | 0 (0) | 1.2e-5 (1.7e-5) |
| 3 to 10 | 1.3e-7 (1.3e-7) | 8.1e-7 (8.3e-7) | 0 (0) | 0 (0) | 3.9e-6 (6.9e-5) |
| 1 to 3 | 8.8e-6 (1.1e-5) | 1.3e-5 (2.2e-5) | 0 (0) | 3.0e-5 (3.5e-5) | -2.4e-5 (7.9e-4) |
| all > 2/3 | 1.3e-5 (4.1e-5) | 1.7e-5 (7.6e-5) | -3.4e-8 (4.0e-8) | -6.4e-7 (9.5e-5) | -8.6e-5 (1.9e-3) |
| 0.3 to 1 | -5.9e-4 (8.1e-4) | -4.7e-4 (8.4e-4) | -1.3e-4 (1.3e-4) | -3.4e-4 (3.7e-4) | -1.7e-3 (4.9e-3) |
| 0.1 to 0.3 | -2.0e-3 (3.5e-3) | -1.8e-3 (3.1e-3) | -1.5e-3 (1.5e-3) | 7.4e-4 (1.1e-3) | -4.9e-3 (9.8e-3) |
| 0.01 to 0.1 | -1.3e-3 (2.2e-2) | 4.5e-5 (4.7e-3) | -4.8e-5 (9.0e-5) | 9.7e-4 (9.7e-4) | 6.4e-3 (2.1e-2) |
| < 0.01 | -1.7e-3 (7.2e-3) | -3.0e-3 (1.8e-2) | -2.0e-3 (5.3e-3) | 2.7e-4 (5.3e-1) | -4.3e-3 (1.4e-1) |

The net over the weight of the gas at that depth:

| depth | bsg | m35 | m35zams | t9 | red supergiant |
|---|---|---|---|---|---|
| 1 to 3 | 2.2e-6 | 4.8e-6 | 0 | 1.5e-5 | -2.8e-8 |
| 0.3 to 1 | -3.9e-4 | -4.3e-4 | -1.0e-4 | -4.9e-4 | -2.9e-6 |
| 0.1 to 0.3 | -3.8e-3 | -4.7e-3 | -2.7e-3 | 2.2e-3 | -1.5e-5 |
| 0.01 to 0.1 | -3.5e-3 | 2.2e-4 | -1.8e-4 | 1.2e-2 | 2.5e-5 |

It does not simply fall with the radial cells: the red supergiant's gas on twice the shells (gas
started at rest, steady light) gives -2.9e-3 against -1.6e-3 at depth 0.3 to 1, -6.2e-3 against
-4.8e-3 at 0.1 to 0.3 and 4.5e-3 against 6.5e-3 at 0.01 to 0.1. What sets the rest is open.

Unmeasured with this form: single cells' acceleration, the part of the most corrugated columns,
and a long run.

An open face's energy flux is the lines' own light out through it, and a bath's half flux in.
The source on the lines moves with the gas, so that light already holds $\tfrac43 vE$ of the gas that
crosses the face, and nothing is added for it (`end_moving`: exact transport). m1's and fld's
half ranges are the lab frame's too; fld's is $H_++v\,(J_++K_+)$ of its own intensity
$I\sim1/(\coth R-\mu)$.

A wall with an imposed flux $\phi$ (all of the lab's): the pressure is taken from the end cell's
middle to the wall by the flux in the gas's frame, $\phi-v(1+n\cdot D\cdot n)E$, $v$ the velocity
of the mass flux through that face. At a closed wall, as below the stars, $v=0$ and $\phi$ is that
flux (`wall_moving`).

The end cells: the $F$ stored in the cell at an open x1 face, which the gas's force there
follows, is not that face's energy flux. Two cases. Radiative shocks at $t = 0.005$, $F/(cE)$ in
the last cell and at its face: -3.5e-6 and 1.4e-6 (Mach 2), -4.0e-5 and 1.5e-5 (Mach 3, 1024
cells). A clear shell between two baths of the same temperature, where $F$ is 0: $|F|/(cE)$ up to
0.82 in the first cell, 0.99 in the last and 0.52 between them (cubed sphere: 0.60, 0.93, 0.73).
In the bsg and m35 states above, the face's flux in that cell changed no digit of the sums
(measured with the earlier form).

### Positivity

How second order and positivity go together (local first-order fallbacks, all counted) is
described in section 1, the method in brief, under **Positivity**.

- **Density** stays above its floor by construction
  (`dfloor_flux_limit`, above).
- **Radiation energy $E$** is non-negative where the implicit operator is an M-matrix: it is
  one wherever the least donor share (capped at 1) suffices, which held in every measured solve
  (stars on sp and cs, shells, radiative shocks; 0 faces with a wrong-signed coefficient), but
  it is not proven for every Eddington tensor and step (the kinetic share has $h^+\ge0\ge h^-$, the
  advective flux takes the smallest donor share that keeps the M-matrix, the off-diagonal
  stress enters in donor-cell form). In a solve that stalls that way, the rest of the
  off-diagonal stress flux goes into the linear operator too (`CrossOperator`). That operator is
  no M-matrix; the preconditioner stays the donor form's, and the fluxes of the solution, limited
  at c E of the donor, are the same. Zalesak limiters on the explicit stage increment and on
  the written-back fluxes keep $E$ above `e_floor`; they scale only the energy flux, so
  momentum is untouched. A floor remains behind them; it takes its energy from the cell's gas
  or its column and is counted.
- **Gas internal energy** is not positive by construction. A step that would make it
  negative is rejected and repeated (backward Euler, then a smaller dt), or the missing energy
  is taken from the radiation of the same cell or its radial column (energy-conserving).

All such events are counted in the end-of-run `vet-positivity` line. Test: every suite deck
runs with no floor raise, no energy created and no `CLEAN WARNING` (`floor_pay` raises the gas
temperature on purpose, and pays it from the radiation); `diffusion` (a top-hat in E at
tau_cell = 1e4 stays within [background, background + amplitude] to round-off) and `marshak`
(a Marshak wave into a cold slab: E and T_gas positive and below the bath values).

### Well-balance: equilibrium envelopes stay at rest

A star in hydrostatic and radiative equilibrium is designed as a steady state of the discrete
equations. The gas sees only the deviation of the radiative force from a reference force that
balances gravity (`force_reference = wb_level`, held by the well-balanced hydro). The steady start
(`steady_init = steady`) begins from the scheme's own discrete equilibrium. The remaining
motion is at the solver-tolerance level, not round-off.

The reference lives on level sets of the effective potential and is rebuilt every step from the
force that the solve gave the gas, carried to the middle of the next step with its rate of change
over the last two steps (not used the first time: a start out of balance changes the force of thin
gas by more than itself). The first step of a fresh start is redone at least twice, and a redo takes
the reference that the redo before it measured. The gas gets the reference in the well-balanced pressure and gives it back
in the radiation solves. The two differ by the space error, so a reference off by $O(\Delta t)$ would
make the velocity first order in time. A step whose $\Delta t$ changes (a retry, a restart) makes its
own. How a star's start column is brought into this balance:
section 4.

The lines are fixed in the mesh, so nothing turns under the gas at rest.

Test: `wb_sp`, `wb_cs` (max |v|/c_s <= 1e-8 over the run). With the dynamic reference on four MeshBlock
rows the bounds are 3e-4 and 1e-3.
`wb_cs` withholds the static radiation force and cannot see a spurious one on the cubed
sphere; `shell_force_cs` (the lateral flux balance) does.

### Order of accuracy in space and time

Each test halves the time step, or the cells, several times and compares neighbouring levels. An
order of 2 means that the difference falls by 4 per halving. The bound holds for the finest pair,
and where two numbers are given for the last two pairs.

| test | what is refined | order of E, F_r, T (v) | required |
|---|---|---|---|
| `order_time` | time step 1/128 to 1/2048, spherical shell ("deck D") with moving gas | E 2.00, 2.00, 2.01; F_r 2.00, 2.04, 1.91 | E, F_r, T >= 1.95 on the pair 1/256, 1/512; the last pair by its error |
| `order_time_mixed` | the same with scattering | E 2.00, 2.00, 2.00 | >= 1.9 on two pairs |
| `order_time_start` | time step, gas that moves from the first step on, on the three grids | E 2.00 (sphere), 1.99 (box), v 1.99 (cube) | E (sphere, box), F (box), v (cube) >= 1.9 |
| `order_time_mid` | the same, cells of 0.25 to 1 optical depths | not recorded | E, F_r >= 1.9 on two pairs |
| `order_steady` | all runs from one shared start | E 1.98 to 2.01 | E >= 1.9 on two pairs, F_r >= 1.9 |
| `order_stiff` | time step, a trapped radiation-acoustic wave with stiff exchange | not recorded | E, v >= 1.9 on two pairs |
| `order_mhd` | time step, a fast wave under `<mhd>`; also stiff, and with Ohmic and ambipolar diffusion | not recorded | >= 1.7 |
| `order_thick` | cells, 10 to 2.5 optical depths each | E 2.10, F_r 2.11, T 2.13 | >= 1.9 |
| `order_space_mid` | cells, 1 to 0.25 optical depths each | not recorded | >= 1.0 |
| `order_space` | cells and time step together, a linear wave in fairly thin gas (N = 16 to 128) | E 2.33, 2.09 | E >= 1.3, v >= 1.7 |

The finest pair of `order_time` differs by 4.5e-7 (E) and 1.7e-6 (F_r), relative. At its last pair the
order of F_r is that of the lines' lag in floats (1.91); with 8 bytes it is 2.00. The finest pair of
`order_space` differs by 1.1e-2 (E) and 9.8e-3 (v).

**The memory of the diffusion part of a face.** A face's energy flux is $(1-w)$ times a telegraph
flux plus $w$ times the rays' own flux (section 1). The telegraph part has a time derivative, so it
needs its own flux of the last step, $F_v^n$, as a memory:

$$
F_v = \theta\,\bigl(F_v^n + \text{the terms of this step}\bigr),\qquad
\theta = \frac{1}{1 + c\,h\,\chi_f},
$$

with $h$ the length of the stage. No real flux exceeds $cE$. Where $|F_v|$ would exceed $cE$ of the
donor cell, $\theta$ is lowered to $cE/|F_v^n + \text{the terms}|$, as if the face absorbed more, so
$|F_v| = cE$ (`FluxCeiling`). The memory and the gradient shrink alike, so a steady flux there is $cE$
at every time step, and the solver's matrix keeps its signs. The bound changes the energy flux only,
not the gas's drag or force. (A cut of $F_v^n$ alone would not do: where it acts step after step, the
steady state itself depends on $\Delta t$.)

**Thin gas.** A settled shell of 0.025 optical depths per cell converges at 2.1 to 2.2 in $E$ for
$c\,\Delta t/\Delta r$ from 64 to 8 (`order_thin_shell`). Shortly after a pulse of light the order is lower.

The order-in-time tests of the suite give second order. In space it holds where the gas is
optically thick, which is where a star's structure is set. In thin gas the number of lines
that cross a cell sets the error, not the cell's width alone.

The time order is that of smooth solutions. Gas set moving at the start (a plume put into a star at
rest) has an initial layer of a few seconds that the steps do not resolve: the part of the velocity
error common to a shell is then first order near the photosphere (at most 6 cm/s at steps of 22 s), and
second order when the run starts 3 steps later. A start out of equilibrium, for example the steady
start in gas held at a fixed temperature, adds a first-order transient; `order_steady` avoids it
with one shared start state.

Where the exchange of energy between gas and radiation is stiff, the two-stage scheme alone would
fall to first order: the fluxes of the second hydrodynamic stage have to see what the exchange does
to the gas. Those fluxes are therefore taken at a state whose momentum and internal energy are the
first stage's plus $(1/\gamma-1)$ times their change in its implicit solve, $\gamma = 1-1/\sqrt2$.
Where that increment $x$ of the internal energy $e$ is negative it is taken as $x\,e/(e-x)$, so the
state stays positive. Only the fluxes use this state; nothing of it is booked (always on; test
`order_stiff`).

**The work of the reference force (`force_reference = wb_level`, `force_reference_work = split`) is
paid by $E$, at the time of each solve.** The hydrodynamics gives the gas the reference force and its
work, and the radiation has to pay that work. The first implicit solve pays $h\rho\,a_{\rm ref} v_r$ at
its own velocity. The second one pays the rest of what the gas has got in the two hydrodynamic stages,
so the sum over the step is exact. An $E$ that follows its sources within a step then sees the work at
the times of the two solves, $t^n+\gamma\,\Delta t$ and $t^{n+1}$, and the scheme stays second order
where radiation pressure dominates.

### Radiation-acoustic waves in every trapping regime

A small sound wave in gas + radiation is damped by the radiation and, where the radiation is
trapped, travels at the mixture sound speed. The scheme reproduces the analytic root of the
linear gas + moment system (with its own closure and exchange) from the free-streaming
($x = 0.01$) through the intermediate ($x = 0.1$, 1) to the trapped limit ($x = 100$), at
cfl 0.3 and the larger dt that `rad_signal_speed_diff` gives in thin gas (2.7 x at $x = 0.01$).

Test: `radwave` (phase speed within 3e-3, damping within 5e-3 per radian, no growth).

**A wave about one optical depth long needs finer directions than a star.** There $J$ and $K$ of
the wave nearly cancel in the energy equation, so a small error of the light's directions is a
large one of $E$. The table gives the amplitude of $E$ after one period for a standing wave in
$\theta$ on a spherical shell, one optical depth a wavelength, against the exact wave. On a sphere
`ray_lc_ang` sets all lines, those from the base too (12 x 8 a base cell at 0.3, both numbers as
1/angle), so this one key makes the error fall. (With 12 x 8 held it hardly falls: 0.529, 0.547,
0.560 in the first row.)

| shell, $P_{\rm rad}/P_{\rm gas}$, $c$ / sound speed, cells a wavelength | 0.3 | 0.15 | 0.075 | exact |
|---|---|---|---|---|
| 0.25 wavelengths thick, 0.001, 1000, 32 | 0.529 | 0.672 | 0.659 | 0.665 |
| 1 wavelength thick, 0.001, 1000, 32 | 0.593 | 0.632 | 0.650 | 0.665 |
| 0.25 wavelengths thick, 1, 10, 128 | 0.068 | 0.127 | 0.122 | 0.118 |
| 1 wavelength thick, 1, 10, 64 | 0.079 | 0.101 | 0.115 | 0.118 |

At `ray_lc_ang` = 0.3, the stars' value, such a wave's $E$ is 11 to 42 % too small. At 0.15 it is off
by +1, -5, +8 and -14 % (the rows in order), at 0.075 by -1, -2, +3 and -3 %. In evolved stars more directions change the light's flux in a cell by at most 1.8 % rms
from depth 0.03 down (three cut-outs), less than half its error from the cells.

### Closure accuracy: beams, shadows, emitting bodies, non-LTE atmospheres

The Eddington tensor and the thin-limit face fluxes come from the rays, so radiation that is
far from isotropic keeps its direction: crossing beams pass through each other, a beam
behind an opaque cloud leaves a sharp shadow, and the field around an emitting cylinder
follows exact transport (M1 merges crossing beams, flux-limited diffusion fills shadows). Each beam
of the test, 4 cells wide, stays straight at its angle and carries the exact energy, and its
energy flux equals the injected flux to 8e-7. A line carries the share of its own strip of the
bottom face. Around
the cylinder E, the energy flux and the face momentum F are within 1.25 % of the exact light of its
cells (L1 outside the cylinder, 32 x 256 lines from a cell).

Test: `idort_beams` (L1 of E within 5 % of 0.062, the beam energy exact to 0.5 %), `idort_shadow`,
`idort_shadow_gl` (L1 <= 0.01), `idort_cylinder` (L1 outside: E and both fluxes <= 0.0125), `nlte_eps1e-1`, `nlte_eps1e-4` (J
against exact transport, L1 1e-4 and 1.3e-3); `idort_beams_mb` (4 MeshBlocks: identical in
tile mode); `shadow` (a clump lit by an isotropic bath: 0.6 % of the unshadowed radiation is
left in the geometric umbra behind it, bound 2 %; regions whose sight lines miss the clump
unchanged to 2 %).

Limitation: a cell takes its light from the lines that cross it. Beside a sharp opaque edge, or behind a
clump one or two cells wide, few lines tell lit from dark, and the light there has the error of that sampling. Uniform
light and a round star are exact.

### Radiation hydrodynamics: radiative shocks and stiff exchange

The coupled scheme holds the Lowrie & Edwards (2008) non-equilibrium radiative shocks close to
their semi-analytic profiles, precursor, Zel'dovich spike and relaxation region included,
without a shift of the shock; the reference is grey non-equilibrium diffusion, so the
difference is mostly the ray closure in the thin precursor. The gas-radiation exchange is
L-stable: at time steps of up to 1e5 relaxation times the gas reaches the exact equilibrium
temperature with the total energy conserved.

Test: `radshock`, `radshock_m5` (Mach 2 and 5: every L1 of rho, v, T_gas, T_rad within
1-2 %, those of rho and T_rad within 5 % of the reference values), `idort_thermal_eq2` (error
of T within 5 % of 2e-3 after 5 steps, energy drift <= 1e-13), `thermal_eq`.

### Diffusion limit: asymptotic preserving

In an optically thick medium the moment equations must reduce to diffusion with
D = c/(3 rho kappa) however thick a single cell is; a scheme without this property is too
diffusive by a factor ~tau_cell. In the thick limit the face energy flux is the compact
diffusion flux $-(c/\chi_f)\,\partial_n(\mathsf D E)$ with no added dissipation, so the
diffusion coefficient is right at every tau_cell.

Test: `diffusion` (a Gaussian pulse: variance growth within 2e-3 of 2 D t at tau_cell = 10,
1e3, 1e5 and 1e-4 in 2-D; measured 8e-4, 8e-8, 1e-10, 9e-7).

### Moving media

The comoving flux and energy are the Lorentz transform's,

$$\mathbf F_0 = \gamma\,(\mathsf I + k\,\boldsymbol\beta\boldsymbol\beta)\,(\mathbf F -
\mathbf a E),\qquad \mathbf a = \mathbf v\Big(1 -
\frac{\mathbf v\cdot(\mathbf v + \mathsf D\mathbf v)}{c^2 + v^2}\Big) + \mathsf D\mathbf v,
\qquad E_0 = \gamma^2\big[(1 + \boldsymbol\beta\cdot\mathsf D\boldsymbol\beta)E -
2\boldsymbol\beta\cdot\mathbf F/c\big],$$

$k = \gamma + (\gamma - 1)/\beta^2$. The rows of $\mathbf F$ hold $\chi(\mathbf F -
\mathbf a E)/c$ and the momentum of the exchanged heat, $\boldsymbol\beta(\kappa_P aT^4 -
\kappa_E E_0)/\gamma$; the row of $E$ the heat $(\kappa_P aT^4 - \kappa_E E_0)/\gamma$ and
the work of the same force. So a uniform medium at any $\beta$ stays as it is, to round-off.
The drag: with $\chi = \kappa\rho$ and $\rho$ the density that the mesh conserves ($\gamma$
times the density at rest) it is $\chi(\mathbf X + 2\gamma^2\boldsymbol\beta\,
\boldsymbol\beta\cdot\mathbf X)$, $\mathbf X = \mathbf F - \mathbf a E$: $\chi\mathbf X$ across
$\mathbf v$, $\chi\gamma^2(1 + \beta^2)\mathbf X$ along it, zero for light at rest in the gas. The
cells' three rows are solved together (`SideDragSolve`), and the gas takes the same. A face
solves for its normal part: the normal gradient's share is a factor of the face's optical depth
(`DragDepth`, `KirchFaces`), the gradient along the face adds
$\theta h c^2\, g_n\, \mathbf g_t\cdot\nabla_t P/(1 + g_t^2)$, $\mathbf g = \sqrt2\,\gamma\boldsymbol\beta$,
to the lagged cross flux (`SideDrag`), with $P = E(1-\beta^2)/(3+\beta^2)$, the pressure less the
rate of the carried flux: nothing is stored or exchanged for it but $\boldsymbol\beta$. Without it a shock
breakout at $0.15\,c$ comes out 1.2 % too bright; in the stars $\beta < 0.004$ and it is below
$3\times10^{-5}$ (test `moving_drag`). Left out: the heat exchange and the lines take
$\kappa\rho$ too, too large by $\beta^2/2$, and the gas is Newtonian (0.7 % of the same flash).
Without $\mathbf v\cdot(\mathbf v +
\mathsf D\mathbf v)$ in $\mathbf a$ trapped light runs ahead of scattering gas by $\beta^2 v$, which
adds up: against diffusion through an optical depth $\tau$ it is $4\beta^3\tau$.

The face flux includes the advective flux of radiation carried by the gas, so radiation
trapped in a moving gas moves with it and a uniform medium at the coupling's fixed point
stays there.

The velocity in the advective flux is that of the gas's own mass flux (`advect_face = hydro`,
the default) or the mean of the two cells (`mean`). With `hydro`, trapped radiation and gas
see the same divergence, so a wave on the grid scale compresses both alike. Tests: `advect_face`,
`advect_face_all`, `star_wave`.

The force on an opaque cell is $\chi F/c$ of the energy flux only if the opacity in the flux
and the pressure at the face weigh the two cells alike: both are taken by optical depth (the
opacity of every inner face, each cell's own distance to the face), and the rays' energy
flux at the theta and phi faces of spherical polar is also interpolated by optical depth, as
at every x1 and Cartesian face. Known limit: out of a glowing cell 0.3 to 3 deep between
thin ones the sideways light is up to 33 to 41 % low (against the rays' own sum). Tests:
`x1_force`, `lat_force`, `lat_dark`.

On the cubed sphere the cell centres are skewed about a lateral
face: only the normal pressure's drop, the one in the face's energy flux, goes by depth, the
rest of the stress is the plain mean; at a panel seam the stress is moved along the seam from
the middle of the two centres to the face's centre. Known limit: where layers 3 or 10 times
as dense cross a seam, the force on the dense cells next to it is still off by up to 6 to 10 %
and on light ones by up to 34 %, no less on a finer mesh (16 and 32 cells
a panel edge). Weighing the shift by the cells' optical depths along the seam does not help.
The lateral stress at a seam face comes from the cells on both sides of the edge, by the share of the
light that crosses the two half cells, and is moved along the seam in the same way; both panels use
one number. The energy flux through a seam face takes the lateral stress as every other face does:
where the light is not isotropic its stress varies along the seam and along r, also there.
Tests: `x1_force`, `lat_force`, `lat_force_cs`, `seam_flux_cs`.

Test: `advect_pulse` (a diffusing pulse advected at v against the same pulse at rest shifted by
v t: L1 <= 3e-3, measured 9.1e-4), `advect_uniform` (a uniform medium at 0.01 c: T changes by
<= 1e-5, measured 5e-10).

### Phi mirror symmetry on wedges

The lines map onto themselves by a step in phi and by the equatorial mirror, for any wedge width, so a
mirror-symmetric state has a wedge-mean $F_\phi$ of zero to round-off.
The fluid's theta wrap face is one face as well, as a cubed-sphere seam: each side records its
own reconstructed face state, the two are exchanged, and both sides solve the same Riemann
problem (hydro and `<mhd>`; under `<mhd>` also the face's B.n, and the wrap's corner EMFs from
the same face stores on both sides). On a uniform theta grid symmetric about the equator the
two copies of the wrap face take one area (`ThetaFaceMirror`). So mass and energy telescope
through the wrap (the `<mhd>` star's axial seed field lost
1.7e-14 of the energy per step there before).

Test: `wedge_sym` (a spherically symmetric shell on 20, 3.7 and 7.3 deg wedges:
$|\sum F_\phi|/\sum|F_r| \le 10^{-8}$; the shell made theta-periodic: the mean $F_\theta$ is
<= 1e-8 of $\sum|F_r|$ after 8 cycles).

### Restart and dt retry: bitwise

The restart file carries the full scheme state (stage slope, cell and face fluxes, the light's lag
along the lines, closure history, ray cut, ledger), so N steps straight and N/2 steps, a restart and N/2 more are identical.
A dt retry restores a full cycle checkpoint, so a retry at the same dt repeats the step
exactly.  The restart file also records every key, and a restart uses the recorded value
(see the restart rule in [KEYS.md](KEYS.md)).

Test: `restart_sp`, `restart_cs`, `dt_retry` (difference 0).

### Reproducibility

- **Same binary, same layout:** bitwise from run to run.
- **MPI rank count:** the sums over the lines are added rank by rank, so another number of ranks
  gives round-off differences. Bitwise (dumps, restart files, `hydro.hst`, `user.hst`) on up to
  N ranks with `ray_lc_leaves = N`, a power of two ([LC.md](LC.md)). With
  `<mesh>/layout_invariant = true` (default) every global, shell or history sum goes
  through an exact binned accumulator, so it does not depend on the order of its terms.
  Test: `mpi_ranks` (1 and 2 ranks), `hst_ranks` (1, 2, 4, 8 ranks on different whole-tile
  layouts, and two layouts with the default tile: histories byte for byte, dumps equal).
- **MeshBlock layout, tile mode** (`layout_invariant_mode = tile`, the default; `layout_tile
  = N`, default 16 on a fresh start, recorded): the
  sums and the multigrid act on fixed N x N lateral tiles. Layouts made of whole tiles are
  bitwise identical when there is one MeshBlock along x1 (or `layout_tile_x1` names the x1
  segments) and, if the theta boundaries are ray
  walls (mirror or vacuum), one MeshBlock along x2, as in the production templates. Splitting
  across such walls gives a round-off difference (below 1e-13 of the largest
  value after 8 cycles, CPU).
- **Different tiles** (two `layout_tile` values, or a deck whose MeshBlocks cannot hold
  16 x 16 tiles and so takes the MeshBlock as the tile): the results differ at the solver
  tolerance, because the preconditioner is tile-local. (`block`, the former default, is a
  tile of the MeshBlock's size.)
- **Floor-held gas** (density or temperature floor with FOFC): with vacuum theta walls the
  trajectory is not reproducible across layouts, since the rays there differ by round-off and
  the floor flag amplifies it (with and without the uniform `fofc_flag_exchange`; a 1e-12
  input perturbation of one block does the same). In the production set-up (tile mode,
  periodic theta) no relative difference above 1e-10 was found in the dumps of 16 cycles
  (compared at that threshold, not byte by byte).

Test: `layout_tile` (1 x 2 MeshBlocks along phi vs one MeshBlock: identical; 2 x 2, which
also splits theta across vacuum walls: bounded at 1e-8); on the cubed
sphere `layout_cs` (one MeshBlock per panel vs 2 x 2: identical).

### CPU / GPU consistency: round-off, not bitwise

One Kokkos implementation runs on CPUs and on NVIDIA and AMD GPUs. The sums are
backend-independent (exact accumulators), and `-ffp-contract=off` (with `--fmad=false` for
CUDA device code) removes fused multiply-add differences. The math libraries (exp, pow, the
EOS) differ between backends, so CPU and GPU agree to round-off on smooth problems and far
below the time-step error on stiff ones, but not bit for bit. See [BUILD.md](BUILD.md) for a
toolchain that does not agree.

Test: the suite on a GPU binary (`tests/vet_clean/README.md`, "GPU builds").

### No silent fallbacks

The scheme never changes method silently. Every backward-Euler redo, dt retry, solver switch
or unconverged acceptance prints a `CLEAN` or `DT_RETRY` line, an exhausted retry is FATAL,
and an unsupported combination of keys (`<mesh_refinement>`, $\hat c<c$, removed keys or values,
missing prerequisites) stops the run with a FATAL error naming the key. Some counted
corrections (paid floor raises, limiter remnants, the automatic backward-Euler back-off
after a stage fallback) are reported only in the end-of-run summary; the floor-gas cap prints every
`floorcap_report` cycles. See [OUTPUTS.md](OUTPUTS.md).

### Valid ranges: no read outside a filled region (code rule)

Every stored array has a declared valid range: interior only, interior plus the ghosts its
last exchange filled (to the depth `dep` the `GhostFill` / `GhostDefer` call names; all
`ng` with 0), or only the shells or layers a build wrote. Rules for new code:

1. **A new stored array states its valid range** in the comment at its declaration, and its
   filler fills exactly that range (or the comment names what is left and why nobody
   reads it).
2. **Paired stencil reads share one validity decision.** Two quantities read at the same
   stencil point and combined in one formula (a
   face's left and right states, a value and the weight it is differenced against) take
   the same stencil, the same weights and the same fallback: if one of them is missing at
   a corner, both fall back together. A fallback taken by one and not the other is a
   layout-dependent operator.
3. **No silent fallback at a block edge.** A bounds test that returns a stand-in (-1, 0,
   the own cell, a clamped index) is legal only at a physical boundary or where the
   stand-in is the same on every layout; a read that can fall off a block's valid range
   for some layout is a missing band, not a case for a fallback.

Test: `geo_poison_{cart,sp,cs,lay}`. With `<rad_vet>/dbg_poison = nan | big` (test only,
read when named, nothing changes without it) every slot outside a valid range is poisoned
after each fill: the ghosts an exchange must fill (they stay poisoned where it does not),
and those past the depth it declares. A poisoned run must equal the unpoisoned one bitwise (NaN, and 1e300
for reads an `fmax` floor would swallow), on blocks split across x2 and x3, 4 ranks and 2:1 layers.

### Cartesian, spherical-polar and cubed-sphere meshes, one implementation

The face and cell kernels are written once in terms of cell volumes, face areas,
centre-to-centre distances and each cell's local orthonormal frame, which each mesh supplies
(the exact AthenaK volumes and areas on curved meshes). Supported: Cartesian 2-D and 3-D,
spherical polar 2-D (axisymmetric) and 3-D (wedges and the full sphere; radial
stretching allowed) and the cubed sphere. The mesh may have layers along x1
(section 3) but no `<mesh_refinement>` (FATAL).

One ray method: the same walk along straight lines on every mesh (`rays/lc_walk.hpp`); only the line
tables differ (`lc_geo.hpp` for spheres, `lc_box.hpp` for Cartesian boxes).
Tests: the `*_sp` and `*_cs` variants above; `order_space` on a Cartesian mesh.

### In the code but not tested

The suite covers the following in part or not at all: the last column says what is tested.

| feature | state | what is tested instead |
|---|---|---|
| spherical polar with the poles (full sphere, `<mesh>/use_polar_boundary`) under the rays | tested with bodies and light at rest (`geo_*_spf`); gas that flows over a pole is not | wedges clear of the poles; the full sphere on the cubed sphere (`*_cs`) |
| stretched theta (`<mesh>/use_grid_stretch_theta`, `theta_plateau`) under the rays | accepted, not tested | uniform theta; radial stretching in the star decks |
| several MeshBlocks along x1 under the rays | the lines do not depend on the MeshBlocks; tile mode needs tiles of the MeshBlock's lateral size; the solve (multigrid tiles, line solves, Krylov partials per MeshBlock) differs at its tolerance unless `layout_tile_x1` is named | `x1_blocks_sp` (ranks and restart bitwise, the difference to one MeshBlock reported); `x1_blocks_cs` (1 and 2 MeshBlocks along x1 with `layout_tile_x1`, 1, 2, 4 ranks and restart: bitwise) |
| several MeshBlocks along x1 on a Cartesian mesh | the same lines, x1 may be periodic; bitwise to one MeshBlock with `layout_tile_x1` | `x1_blocks_cart` (open shadow and periodic radwave: 1 / 2 / 4 MeshBlocks and 2 ranks bitwise) |
| `star_vet` (and its drive) with several MeshBlocks along x1 | spherical-polar wedges: the problem generator works on the global radial column (`x1rows::Column`, index i + nx1 lx1): the IC grid and its fine-grid margins, the balanced IC march, the thin-atmosphere module force, the frozen and adaptive MLT faces, the equilibrium start, the drive's shells, potential and face sums (exact, `repro::HistSums`); the history picks its faces by global x1 index (each face once); the radial faces and centres come from the global x1 index under `<mesh>/layout_invariant` (spherical polar and cubed sphere); with `layout_tile_x1` bitwise to one MeshBlock along x1 (1, 2, 4 MeshBlocks, 1, 2, 4 ranks, restarts at cycle 0 and later: the tiny BSG, `star_small` and the RSG deck on a wedge); the cubed sphere keeps one MeshBlock along x1 (rad_vet), the drive and `mlt_closure = adaptive` need `layout_invariant` (FATAL otherwise) | `x1_blocks_star` (2 MeshBlocks along x1 vs 1, 2 ranks, restart; the drive's ledger on) |
| radiation with MHD (`<mhd>` in place of `<hydro>`; `RadiationVet::EmagBuild` takes \|B\|^2/2 out of the gas energy) | accepted with the SDIRK2 stages of the stars (the stage-1 solve takes the field B^n + g (B* - B^n) through \|B\|^2/2, B* and the flux state's EMFs take the stage-2 CT update with the Heun weights; second order also where the exchange is stiff and with Ohmic and ambipolar diffusion explicit in the stages, `order_mhd`), tested on small boxes and shells of the three geometries with Ohmic and ambipolar diffusion, ideal and general EOS (`mhd_vet`, `mhd_geneos`, `mhd_equil`), linear waves (`mhd_radwave_sc`) and well-balanced envelopes (`mhd_wb`: a field's own J x B truncation is not withheld), a star only as a short test (star_vet on spherical polar with a weak seed field, smallest beta 1e5; the floors, `fofc_retest`, `dfloor_flux_limit`, `floorcap_rho`, `dt_floor_courant` and the signal-speed taper as under `<hydro>`, `merge_lat_rc` FATAL); with super-time-stepping (`mhd/use_rkg_sts`) the super-steps lie outside the step and lend their heat to its last solve, second order with a resistivity that follows the temperature (`mhd_joule`); `<hydro>` and `<mhd>` together are FATAL | hydrodynamics only |

## 3. Layers: finer and coarser angles along the radius

**The problem.** A wedge of a star needs fine angles only where it convects. On a uniform
angular grid the arc length of a cell, $r\,\Delta\theta$, also shrinks inward, so the deepest
cells, where nothing small happens, are the narrowest and set the time step. The blue
supergiant deck (`inputs/stars/prod/bsg.athinput`) with 256 cells over 60 degrees would have
cells of 1.63e10 cm along r but only 5.7e9 cm along theta at its inner face.

**How it works.** `mesh/layer_f` cuts the mesh along x1 into layers. Each layer is a whole number
of MeshBlock rows and has one lateral resolution of its own; neighbouring layers are equal or
differ by a factor 2 in each lateral direction. Every MeshBlock has the same number of cells, so
a coarse layer simply has fewer, wider MeshBlocks.

The only new places are the x1 faces between two layers, where one coarse face covers 2 x 2 fine
ones (2:1 faces). There is no coarse-fine boundary in theta or phi, and no corner between levels.

- **Ghost cells.** The fine side reads the coarse cells with limited lateral slopes that keep each
  coarse cell's mean. The coarse side reads the volume mean of the fine cells. Nothing is
  interpolated along x1: a ghost cell is the other layer's own cell at its true radius.
- **Fluxes.** The flux of a coarse face is the sum over its fine faces,
  $A_c F_c = \sum_f A_f F_f$, and the flux of $m_\phi$ takes each face's mean lever arm
  $\bar R_f$: $A_c \bar R_c F_c = \sum_f A_f \bar R_f F_f$. What leaves one layer enters the
  next, so mass, energy, the radial momentum budget and the gas's $L_z$ close across the
  interface.
- **The implicit solve** has one energy flux per fine face and takes the same sums, so $E$ is
  conserved there as well. The layers are solved together as one linear system.
- **The rays** cross the interfaces as straight lines. The coarse side of a face takes the sum of its fine faces'
  light, so no light is lost or counted twice.

**The bsg deck** (all values from the deck; 16 x 64 x 64 cells per MeshBlock). Above 20 Rsun it is
the grid of the Athena++ run it follows: 192 x 128^2 cells with one refined level at 35-55 Rsun.
Below lie the attached damping cells (section 4), a layer of their own:

```
nx1 = 272                         # 17 rows of 16 cells
layer_f    = 4:2:1:2              # lateral coarsening of each layer, from the lowest face up
layer_rows = 1:3:8:5              # MeshBlock rows of each layer
layer_x1   = 1.3914e12:2.43495e12:3.82635e12   # the interfaces: 20 (x1min), 35 and 55 Rsun
layer_order = column              # a rank's MeshBlocks span all rows of its columns
```

| layer | r [Rsun] | rows x 16 = cells along r | dr [Rsun] | lateral cells over 60 x 60 deg | MeshBlocks |
|---|---|---|---|---|---|
| attached | 14.4-20 | 1 x 16 = 16 | 0.386-0.317 | 64 x 64 (`f` = 4) | 1 x 1 = 1 |
| 1 | 20-35 | 3 x 16 = 48 | 0.3125 | 128 x 128 (`f` = 2) | 3 x 4 = 12 |
| 2 | 35-55 | 8 x 16 = 128 | 0.15625 | 256 x 256 (`f` = 1) | 8 x 16 = 128 |
| 3 | 55-80 | 5 x 16 = 80 | 0.3125 | 128 x 128 (`f` = 2) | 5 x 4 = 20 |

A row count thus sets how finely a layer is cut along r: `layer_rows` gives each layer its own
uniform dr, with any ratio between layers (2 here). 16 is the largest number of cells that divides
48, 128 and 80. The 161 MeshBlocks hold 10.6 million cells, against 17.8 million for the same rows
at full angles. Without `layer_rows` the
interfaces must lie on the MeshBlock edges of the mesh's one radial grid, and `mesh/layer_f1` can
coarsen x1 by factors of 2 (the two keys exclude each other).

**Three ways to change the resolution:**

| | `layer_f` (layers) | `hydro/merge_lat_rc`, `_f` (merged cells) | AthenaK's own refinement (`<mesh_refinement>`) |
|---|---|---|---|
| what changes | the grid itself: whole layers of MeshBlocks, fewer cells | only the gas: below a radius, groups of f x f lateral cells take one group value after every stage; the grid, the radiation and the rays stay fine | an octree of blocks, refined in all directions at once |
| saves | cells, memory, time step | the time step only (the CFL condition takes the group's width) | cells, memory |
| coarse-fine faces | x1 only | none (the group's own fluxes cancel) | all directions |
| used by | bsg | t9, m35mms, m35zams, in the attached cells (section 4) | not available with `<rad_vet>` |

**Not allowed** (the run stops and names the reason):
- layers with `<mesh_refinement>`, with `merge_lat_rc`, `<radiation>`, `<hydro>` and `<mhd>`
  together, particles, self-gravity, relativity, the shearing box, or the implicit transverse
  conduction; a 1-D mesh;
- factors that are not powers of 2, that jump by more than 2, or whose finest layer is not 1;
- `layer_f1` with `layer_rows`; a periodic x1 whose first and last layers differ;
- `merge_lat_rc` with `<mhd>`, with refinement or with `polar_ring_avg`, or groups that do not
  fit into a MeshBlock.

With several MeshBlocks along x1, as here, `mesh/layout_tile_x1` must be named (16 in the deck).
Attached cells (section 4) can be a layer of their own: `layer_rows = 1:...`, `x1_head_n` = the
MeshBlock's nx1 and the first `layer_x1` = `x1min`. No line of light runs there (section 4), and
the lines' lanes then come from the coarsest of the layers above.

**Tests.** `layer_rays` (restart bitwise), `layer_face` (the radiation moves with the gas's
own flux through the interface; energy, mass, $L_z$ with the ledger to 1e-13), `layer_limits`
(the positivity limiters at the interfaces), `layer_spin` (no false rotation in the first coarse
row of a small star), `layer_phi` (a mirror-symmetric field stays so on the layout 2:1:2).

**Limits.**
- $L_z$ of gas + radiation *without* the ledger is exact only where the thin weight is 0,
  across the 2:1 faces too (`layer_lz`, `layer_sc6`). The thin share's loss is booked in the
  ledger and not returned (section 2, Angular momentum). With the ledger the sum is exact.
- A layered cell costs more than a cell of a uniform mesh: 1.2 times on four A100
  ([PERFORMANCE.md](PERFORMANCE.md), section 5).
- An interface is a jump in resolution. Put it where the flow is smooth.

## 4. The inner boundary: closed wall, damping, attached cells

**The problem.** The decks cut the star far below the surface and replace the rest by a wall.
Three things go wrong at such a wall if nothing is done. Waves and downdrafts reflect from it.
The wall cell's own discretisation error pushes the gas. And a start column that is balanced
only on paper, not on the grid, sends a kick through the star.

**The closed wall.** No mass, energy or tangential momentum passes the inner face; only the
pressure acts on it (`StarWallFlux`). The star's luminosity enters as radiation, as a fixed flux
$F_{\rm in} = L/(4\pi r_{\rm wall}^2)$ (`rad_vet/implicit_flux_x1min`, with
`implicit_bc_x1min = flux`). $r_{\rm wall}$ is the real inner face, so the value changes when
cells are attached below the star.

**The wall slope (`hydro/wall_wb_onesided`, default true).** The well-balanced hydrodynamics
splits the gas into a hydrostatic background and a deviation, and reconstructs only the deviation.
In the wall cell there is no neighbour below, and the usual limited slope becomes flat. That
leaves a small unbalanced force, which shows up as a standing odd-even pattern of $v_r$. The wall
cell c therefore takes its slope from the interior neighbour n alone: the step between the two
cells' own states, each carried to the face they share along its own background, over the distance
of the centres:

$$
s = \frac{(b_n + q_n')_{\rm face} - (b_c + q_c')_{\rm face}}{\Delta r}.
$$

Here $b$ is a cell's background and $q'$ its deviation from it. A real deviation gives its full
gradient. Gas at rest gives none: the balance of the scheme is that both backgrounds reach the
face with one pressure. (Compared at the centres instead of the face, the curvature of the two
walks leaves a third-order push, $4\times10^{-5}\,g$ at $\Delta r = 0.18\,H_p$, and a standing
$v_r$ in the wall cell that carries no mass.) There is no limiter, because it would clip the
smooth extremum that every wave has at a closed wall. In a pulse test against closed walls the
error of the wall cell falls at order 2.0, against 1.2 with a limited slope.

**The slope in the other cells** is limited (van Leer) as usual, from the same two steps, one at each
of the cell's faces (`WBFaceDev`; with `nghost` >= 3, else the steps are taken at the centres).
Compared at the centres, the background walked over a whole cell misses the neighbour by the change
of its own gradient. In a smooth star that change has one sign, and the limiter removes it. Where
it turns its sign from cell to cell, as at the bins of the opacity table, it passes: the blue
supergiant at rest was pushed by up to 5e-6 g, up and down in turn. With the steps at the faces
the first step of the balanced star pushes no shell by more than 4e-9 g (blue supergiant, no seed). A true gradient
is kept: waves and strong flow (Mach 0.3) in stratified gas converge at order 2.0 to 2.1 as before.

**The damping layer (`problem/star_damp_*`).** Next to the wall the gas is slowed down so that
gravity waves sent inward are absorbed instead of reflected. With $r_d$ the top of the layer the
rate is

$$
a(r) = g_{\max} N\,\sin^2\!\left(\frac{\pi}{2}\,\frac{r_d - r}{r_d - r_{\rm wall}}\right),
$$

zero with zero slope at $r_d$ and largest at the wall ($g_{\max} N$, with $N$ the buoyancy
frequency there). In every hydro stage

$$
\frac{d(\rho\mathbf v)}{dt} = -a\,\rho\mathbf v,\qquad
\frac{dq}{dt} = -a\,\bigl(q - \langle q\rangle\bigr),\quad q = \rho,\,U_E ,
$$

where $\langle q\rangle$ is the mean over the shell. The terms are integrated with exponentials,
so a large rate does not limit the time step.

- *Damped:* all three momentum components, and the sideways differences of density and gas energy.
- *Not damped:* the shell means of density and energy, so every shell keeps its mass and
  energy (the kinetic energy taken out stays as heat); the radiation $E$ and $\mathbf F$.

The depth is counted in radial wavelengths of a gravity wave. A wave of degree $l$ and frequency
$N/2$ has $\lambda_g = 2\pi r/(\sqrt{l(l+1)}\,\sqrt3)$; `star_damp_l = 16` picks the degree and
`star_damp_d = 1.5` the number of wavelengths.

**Attached cells.** The stars need their grid for the star itself, so the layer lies in cells
attached *below* the original inner face:

- `mesh/x1_head_n` cells of total depth `mesh/x1_head_d` [cm]. Their widths grow downward by a
  constant factor. `x1min` keeps its meaning, and every face at and above it is unchanged to the
  last bit. `mesh/nx1` and `meshblock/nx1` count the star's cells plus the attached ones.
- `problem/star_damp_head = true` puts the damping layer exactly into the attached cells.
- `hydro/merge_lat_rc` = `x1min` merges the gas sideways in the attached cells, by
  `merge_lat_f`. Their smaller radius would otherwise cut the time step. (bsg, with layers: the
  attached cells are a layer twice as coarse as the one above.)

| deck | cells | depth | dr, top to bottom [cm] | `star_damp_n` [1/s] | `star_damp_gmax` | `merge_lat_f` |
|---|---|---|---|---|---|---|
| bsg | 16 + 256 | 3.9e11 cm = 1.5 waves at their local length | 2.2e10 - 2.7e10 | 3.3e-5 | 1 | none (`layer_f` = 4) |
| t9l62 | 23 + 512 | 5.56e11 cm = 1.5 $\lambda_g$ | 1.2e10 - 4.2e10 | 2.17e-5 | 1 | 2 |
| m35mms | 44 + 336 | 2.23e11 cm = 1.5 $\lambda_g$ | 9.7e8 - 1.4e10 | 1.21e-4 | 1 | 4 |
| m35zams | 40 + 384 | 4.0e10 cm = 1.5 $\lambda_g$ at $l$ = 64 | 2.4e8 - 2.6e9 | 3.74e-4 | 1 | 2 |

The depths of the first three are counted at $l$ = 16; $\lambda_g$ is its length at `x1min`. In bsg
it shrinks by 28 % down to the wall, which is why 3.9e11 cm hold 1.5 of them. The wedge of m35zams
is only 0.064 rad (3.7 deg) wide, and on its periodic sides no wave longer than the wedge fits: the
lowest degree is $l \approx 2\pi/0.064$ = 98. Its layer is therefore made for shorter waves. It is
1.5 $\lambda_g$ deep at $l$ = 64 and 2.3 $\lambda_g$ at $l$ = 98 (it would be 0.38 $\lambda_g$ at
$l$ = 16, which the wedge cannot hold).

**How much it absorbs.** Measured in the lower part of the bsg column, with the gas alone (the
radiation force held fixed). One gravity wave of degree $l$ = 12 and frequency $N/3$ is sent at the
wall; the table gives the reflected over the incoming amplitude (with a layer it was steady over the
last 2 to 4 periods of the run):

| layer | measured | linear theory |
|---|---|---|
| none | 0.56, still rising | 1 |
| $g_{\max}$ = 3 | 0.067 | 0.111 |
| $g_{\max}$ = 1 | 0.020 | 0.026 |

More damping is not better: a rate that rises too steeply is itself an obstacle that reflects the
wave. The four decks therefore take $g_{\max}$ = 1. (The run without a layer had not yet reached its
final value.) The same test in each star's own column:

| column | $g_{\max}$ = 3 | $g_{\max}$ = 1 |
|---|---|---|
| bsg, layer inside (table above) | 0.067 | 0.020 |
| bsg, the deck's attached layer | 0.024 | 0.015 |
| m35mms | 0.066 | 0.046 |
| m35zams | 0.024 | 0.014 |
| t9l62 | 0.144 | 0.120 |

In m35zams and in the attached layer of bsg the difference is within the error of the fit. In t9l62
the wave is read over the first five periods: then the column's own unstable layers above
$r$ = 2.3e12 cm outgrow it.

**How fine the boundary cells must be: dr <= H_p/3 at the bottom.** A hydrostatic background
walked across a cell is wrong by about $(\Delta r/H_p)^2$, with
$H_p = p_{\rm gas}/(\rho\,(g - a_{\rm rad}))$ the scale height of the gas. A thick cell therefore
starts with a small net force that has nothing to do with the star, and this force drives a flow
that reaches the star's first cells. Measured on small pieces of the two decks (64 x 32 or 64 x 64
lateral cells), at the start and after 10 steps:

| star | attached cells | dr/H_p at the bottom | largest net force / g | largest mean $\lvert v_r\rvert$ there [cm/s] | in the star's first cell [cm/s] |
|---|---|---|---|---|---|
| t9 | 10 | 0.98 | 1.9e-4 * | 856 | 10.4 |
| t9 | 16 | 0.52 | 6.1e-5 | 382 | 3.9 |
| t9 | 23 | 0.31 | 1.4e-5 | 131 | 1.8 |
| m35zams | 21 | 0.33 | 9.4e-5 * | not measured | not measured |
| m35zams | 30 | 0.21 | 4.0e-5 | 33 | 0.06 |
| m35zams | 40 | 0.14 | 1.8e-5 | 15 | 0.05 |
| bsg (full size) | 16 | 0.18 | 2.0e-5 ** | 87 | 2.1 |

(* with one round of the start's balance instead of three. ** from the speed after 10 steps.)
H_p/3 is a working rule, not a threshold: m35zams meets it with 21 cells and runs with 40. Look at
the largest speed over *all* attached cells, not at the wall cell alone; with 10 cells on t9 the
wall cell moved at 12 cm/s and the second cell at 856. (Measured before the start's rounds
balanced the wall cell and before the slopes were taken at the shared faces, above.)

**Why the rays skip the attached cells.** They are very opaque, so the closure there is the
diffusion limit anyway (section 1, where the rays start). The ray cut gets a fixed lower bound
of `x1_head_n` + `ray_cut_pad` cells. No line is walked below it, which
saves memory. If the state ever asks for a deeper cut the run goes on with the bound and prints one
warning. If a cell down there is thin at the start, the bound is not set.

**The balanced start.** Damping cannot repair a start column that does not balance on the
grid, so this belongs to the boundary as well. The deck's column is adjusted in two steps before
the first time step.

1. `star_ic_balance = true`, `star_ic_balance_t = newton` (the defaults): below an anchor cell (3
   optical depths under the top) density and temperature are solved for all cells at once, so that
   the code's own face fluxes carry $L$ and its own face pressures balance.
   `star_ic_balance_pin = anchor` keeps the column's density and temperature at the anchor and
   lets the wall adjust. `star_ic_aref_share = true` takes the radiative acceleration exactly as the
   run will apply it to a cell; with the plain mean of the two faces the attached cells started
   with a net force of 1.6e-2 g, with this key 7e-5 g. `star_ic_balance_ghost = true` lets
   the ghost cells follow, which balances the first face above the wall. All three are what a fresh star start
   takes by itself.
2. `star_ic_equil = true`: the radiation is relaxed in the given gas, its force on every cell is
   measured, and the density of every cell above the wall is integrated again from the wall outward
   against this force. The column of step 1 is balanced against the diffusion force; the rays' force
   differs from it by 1e-6 g deep in the star and 2e-3 g near the photosphere, and only a round takes
   that difference away. The rounds end when the largest imbalance is below 1e-9 g
   (`star_ic_equil_tol`) or falls no further (`star_ic_equil_last_march = true`), and
   `star_ic_equil_maxit = 60` is only a ceiling. A round integrates at the temperature that
   relaxed with the old density. Near the peak of the iron opacity this overshoots, and the
   plain rounds of m35mms and t9l62 grow. So the next column is the combination of the last 20
   rounds with the least change left (Anderson mixing), taken for density, temperature and
   radiation energy together. A round after the first therefore needs only one radiation pass,
   at a step of 1e6 light-crossing times: the rounds relax the light and the density at once.
   After six rounds that bring no smaller imbalance the start goes back to the best round,
   relaxes its light to `steady_tol` and goes on from there; when that brings nothing either,
   the run starts from the best round. `star_ic_equil_accel = true` holds the measured
   acceleration and not the force per volume, which matters in the optically thin top.
   With a frozen convective flux (`mlt_flux_frozen`) a zone that somewhere carries more than the
   light keeps the column's temperature gradient, and its temperature takes one factor,
   $(L_{\rm in}/L)^{1/4}$ a round with $L$ at its outer face: convection sets the gradient, the
   layers above set the level. All other cells are in radiative equilibrium under the column's
   convective flux. The error of $L$ then counts as an imbalance.

What imbalance is left leaves the wall as one sound pulse and crosses the star. On m35zams its
peak rms velocity at `x1min` was 533 cm/s with 21 attached cells and 49 cm/s with 40.

**What to watch in the history file.** `L_bot`, the flux one cell above the wall, is *not* a
diagnostic when cells are attached. It is the comoving flux $F - \tfrac43 v E$, and deep down $E$
is so large that a tiny velocity matters: in the bottom cells of m35mms ($T$ = 5.9e6 K, $E$ =
9.3e12 erg/cm^3, $F$ = 4.15e14 erg/cm^2/s) $\tfrac43 v E$ equals the whole flux at $v$ = 33 cm/s.
Use `L_r0`, the same quantity at the star's original inner face `x1min`, and `v1sq_r0`, the mean
$v_r^2$ of the cell above it. `L_r0 / L_in` should stay near 1. Both columns exist only with
attached cells ([OUTPUTS.md](OUTPUTS.md)).

**Tests.** `wb_star` (the balanced start of a small supergiant: $v_r/c_s$ <= 1e-3 in the interior
after 20 steps, sideways <= 1e-7), `merge_lat` (merged cells keep mass, energy and angular
momentum), `wb_sp`, `wb_cs` (an envelope at rest between walls).

**Limits.**
- The suite checks that a star with these cells and this layer stays at rest and restarts bit for bit
  (`star_layer_sp`, `star_layer_cs`), and the order in time in the layer (`order_star_column`). How much
  a layer absorbs was measured for one wave in one star, with the gas alone.
- The layer takes out momentum and angular momentum. Their loss is not written to the $L_z$
  ledger; with `hydro/p_ledger` it appears in the class `gap`.
- `star_damp_n` is a fixed number from the start column. It does not follow the star.
- `merge_lat_rc` works with `<hydro>` only (FATAL with `<mhd>`).

## 5. Time-dependent rays

**The problem.** In optically thin gas light needs time to cross a cell, and the moments $E$ and
$\mathbf F$ know this: their equations have time derivatives. If the Eddington tensor came from
rays of a *steady* state, the closure would react at once where the moments react with a delay, and
the step would be first order in time at best. So the rays carry the time derivative too.

**One step of one line.** Each line solves

$$
\frac1c\,\frac{\partial I}{\partial t} + \hat n\cdot\nabla I = \chi\,(S - I).
$$

The light is taken apart: $I$ = the steady light of the present gas + the lag $e$ behind it. The steady part is a
plain walk along the line. The lag is what the line holds from step to step: it moves along the line, fades
with the optical depth, and is fed by the changes of $S$ and $\chi$ since the two past states. It is exactly 0 where nothing
changes, so a gas at rest has the steady light to the last bit. How the lag is stored: [LC.md](LC.md).
With `ray_lc_old = 0` there is no lag (steady light).

**One walk per step, second order.** A step has two implicit stages (SDIRK2), and each needs a
closure at its own time: $t^n + \gamma\Delta t$ with $\gamma = 1 - 1/\sqrt2$, and $t^{n+1}$.

| stage | closure from | lines walked |
|---|---|---|
| 1 | a straight line in time through the ray moments of the last two steps, at $t^n$ and $t^{n-1}$, extended to $t^n + \gamma\Delta t$ | no |
| 2 | the lines themselves, walked once with the stage's first iterate of $E$, $T$ and $\mathbf F$, from $I^n$ and $I^{n-1}$ | once |

The first iterate of stage 2 is solved with the same line, extended to $t^{n+1}$, because its $E$
and $\mathbf F$ are the source of the walk.

The thermal part of that source, $\kappa_P aT^4 - \kappa_E E$, is the small difference of two large
terms where $\kappa_P \gg \chi$ (2000 times at a giant's photosphere). The $T$ of the iterate
balances the gas row at the flux and the opacities of the pass before, so with the new ones it
leaves a false remainder of that size in $S$: $E$ and $T$ of an evolved star's photosphere (t9)
swung with a period of a few steps. So the source takes the $T$ that balances this stage's gas row at
the walk's own $E$, $\mathbf F$ and opacities, $e(T) + \gamma\Delta t\,c\kappa_P aT^4 = e_* +
\gamma\Delta t\,c\kappa_E E$, one scalar root a cell. $e_*$ is the gas energy the stage starts from with the heat of the rest of the row; a merged lateral group has
one root. $T$ of the gas itself is that of the implicit solve as before.

The walk of stage 2 is a BDF2 step, which is second order and needs two old states. With
$w = \Delta t/\Delta t_{\rm old}$ the ratio of this and the last time step, the time derivative is
$q\,(I - I_*)$ with

$$
q = \frac{a_0}{c\,\Delta t},\qquad a_0 = \frac{1 + 2w}{1 + w},\qquad
I_* = \frac{1}{a_0}\left[(1 + w)\,I^n - \frac{w^2}{1 + w}\,I^{n-1}\right].
$$

The moments of this walk are the closure of stage
2 and, one step later, the newest point of the line in time for stage 1. When the step is accepted its light
becomes $I^{n+1}$ and $I^n$ becomes the older level. A step that is retried never overwrites them.

The line in time in stage 1 has three safeguards. It reaches at most 2 step lengths ahead (the most the
time step may grow at once, so a step after a retry is one as any other), else the newest
moments are held. Each cell takes only the share $r(2 - r)$ of the way past the last set, $r$ between 0 and 1 the ratio
of its last two changes per time, so a change that turns back is not carried on, and a smooth one keeps second
order. Last, where the extended moments are not possible for any light that is nowhere negative, each cell is brought
back by what is lacking and no more, whatever its neighbours do: the normal momentum flux of the light through
a half range is held between 0 and that light's flux, then the least isotropic light is added with which all moments fit.

**Start.** The first walk of a fresh run is steady and gives $I^0$. It is made of the gas at $t^0$, though the
hydro has already moved it on: the light of the moved gas is wrong by $O(\Delta t)$, and so is the whole run. The first step is a
backward-Euler step, redone with the closure of its own end state until that settles (at most 20
times). As long as the two old states or the two old moment sets are missing, both stages walk the lines
($q = 1/(c\,\gamma\,\Delta t)$, each from its own stage vector).

**Where the rays are cut.** In opaque gas $I$ is known: it is the diffusion limit. So the walk
starts at a shell some way below the photosphere (section 1). The lines reach `ray_cut_pad` = 16 shells
below the cut, so that it can move without new lines.

**What is kept, and where.**

| array | size per cell | where |
|---|---|---|
| lag of $I^n$ and $I^{n-1}$ | a mean and a slope for each stretch of each line, both ways | GPU |
| $\chi$ and $S$ of the two past states | a few numbers per time | GPU |
| ray moments of three times | a few tens of numbers per time | GPU |
| checkpoint for a retried step | the gas and radiation state, not the lines' light | `time/dt_retry_host = false` (default): GPU; `true`: host |

`time/dt_retry_host` changes no bit. It moves memory off the GPU at the price of copies, which run in
pieces behind the kernels. The production decks keep everything on the GPU, except t9l62, which keeps the checkpoint of a
retried step in the host's memory (`time/dt_retry_host = true`).

**Restart.** The restart file holds the lag of $I^n$ and $I^{n-1}$, $\chi$ and $S$ of those states, their
times, the last two moment sets with their times, and the ray cut with its counters. A restarted run therefore
takes the same single walk in its first step and continues bit for bit on the same number of ranks, with
`ray_lc_leaves` named on any number up to it (`restart_sp`,
`restart_cs`, `lc_ranks_cs`).

**Keys.** `ray_lc_old`, `ray_lc_past`, `rays_td_init`, `ray_cut_*` ([KEYS.md](KEYS.md)).

**Tests.** `order_time`, `order_time_mixed`, `order_time_mid` and `order_steady` (order in
time, section 2), `restart_*`, `dt_retry`, `dt_retry_rst`, `bath_thin`.

**Limits.**
- The order in time is that of smooth solutions. A start far from equilibrium shows a first-order
  transient; `order_steady` starts all its runs from one shared state for that reason.
- A step so short that light crosses less than a stretch asks for finer stretches and so for more memory. A
  retried step keeps those of the step it began with.

## 6. Mixed precision: the build with smaller rays

**The problem.** A star keeps the light of past steps, and its size sets how many GPUs the star needs. Storing past
states in single precision (4 bytes instead of 8) breaks the second order in time: the time derivative is a small
difference of large numbers, and as the step shrinks the change in one step falls towards the last digit of a float
(6e-8 relative). In a slowly changing star the lost digits are not random, so the errors add up.

The lag along the lines (section 5) is that difference itself, so it is kept in floats in every build. What needs more
digits are the past states of the cells and the moments of past steps.

**The 5-byte form (`PackReal`).** A float has 8 bits for the exponent and 23 for the mantissa. A
fifth byte makes that 31 bits: the same range as a float, but a relative rounding error of 2.3e-10
in place of 6e-8. The value is unpacked to a double before any arithmetic and packed again once when
it is stored.

| | `Athena_VET_RAY_FLOAT=OFF` (default) | `=ON` |
|---|---|---|
| gas, $E$, $\mathbf F$, the linear solve | double | double |
| the walk along the lines, the closure of the stage | double | double |
| the lag along the lines | float | float |
| $\chi$ and $S$ of the two past states | double | 5 bytes |
| ray moments kept for the line in time | double | 5 bytes |

The restart file holds each array as the memory does. Files can also be packed without loss
(`<output>/compress = true`).

**The production launch uses `ON`**, with the host keys off, except `time/dt_retry_host` in t9l62's deck.

**What cannot be mixed.** Choose the build at the start of a run and keep it.
- A file written by the `ON` build is exact for it, so its restarts are bitwise. The double
  build of the same code can read it and goes on in double, no longer bitwise.
- Do not continue a double run with the `ON` build. The code does not refuse the file, but it
  rounds the past states when it loads them, so the run is not a continuation of the double one.
- Older binaries that do not know the 5-byte form stop at such a file with a broken-header message.
  The file is fine ([RUN.md](RUN.md), Size of the restart and snapshot files).
- `ON` needs a double-precision build of AthenaK (not `Athena_SINGLE_PRECISION`).

**Tests.** The suite runs with either build; `order_time`, `restart_sp` and `restart_cs` are the
ones that decide. Its reference values were made with the double build.

## 7. Code map

![One time step](figures/flow/step.svg)

[WORKFLOW.md](WORKFLOW.md): flow charts of a step, a stage, the closure and the linear solve, and the list of files.
Start in `src/rad_vet/rad_vet_tasks.cpp`.  Outside `src/rad_vet`: `driver/driver.cpp` (the step), `driver/dt_retry.cpp`
(checkpoint), `utils/imex_sdirk2.hpp` (tableaux), `utils/repro_sum.hpp` (layout-invariant sums),
`utils/x1_rows.hpp` (MeshBlock rows along x1), `bvals/physics/rad_vet_bcs.cpp`.

## 8. How to cite

- AthenaK: J. M. Stone et al. (2024), arXiv:2409.16053.
- This radiation scheme: a method paper is in preparation; until it appears, cite this
  document with the commit hash of the code you ran.
- The VET approach it follows: Jiang, Stone & Davis (2012), ApJS 199, 14 (Godunov radiation
  MHD with a variable Eddington tensor in the mixed frame); Menon et al. (2022), MNRAS 512,
  401 (VETTAM: VET from ray tracing, coupled implicitly to hydrodynamics).
- Methods it builds on: Ma, Pakmor, Justham & de Mink (2025), arXiv:2503.16627 (mixed-frame
  β terms); Jiang (2021), ApJS 253, 49 (implicit discrete-ordinates radiation, level-symmetric
  sets, scattering split); Davis, Stone & Jiang (2012), ApJS 199, 9 (VET from short
  characteristics); Krumholz et al. (2007), ApJ 667, 626 (mixed-frame sources); Alexander
  (1977), SIAM J. Numer. Anal. 14, 1006 (SDIRK2); Zalesak (1979), J. Comput. Phys. 31, 335
  (flux-corrected transport).
