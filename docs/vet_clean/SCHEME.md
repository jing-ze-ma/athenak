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
  second order in optically thick gas; in thin gas the rays' footprint sets the order, which may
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
- **Many angles.** The Eddington tensor comes from rays along a fixed set of directions, 126 in
  the star templates (Gauss-Legendre 7 x 18). Crossing beams pass through each other, and a clump
  leaves a sharp shadow (0.6 % of the radiation left in its umbra); an M1 closure merges the
  beams and fills the shadow (tests `idort_beams`, `shadow`).
- **Speed.** 57 d of a blue supergiant (16.8 million cells) in 6.0 h on one node of 4 H200;
  48-96 times faster in wall time than the Athena++ CPU runs of the same three stars, which
  differ in hardware, angles and cells ([performance page](PERFORMANCE.md)). A step costs one ray
  sweep (these runs were made with two); the implicit solve took 53-73 % of a cycle, the rays 15-38
  %. Maps and
  movies of the runs: the Gallery page of the documentation site.
- **Iterations per step.** A step has two implicit stages. In the four finished star runs (an
  earlier version of the code, the same solver) a stage takes
  2.2-4.1 Newton passes on average (mostly 2 to 5), each one linear solve of 5.5-7.4 BiCGStab
  iterations on average, so 15-24 iterations per stage, plus the ray sweeps. No step had
  to be retried or redone (0 of 380,141 steps; from the solver's per-stage log lines).
- **Conservation and positivity.** Gas + radiation energy and mass are conserved to round-off,
  $L_z$ exactly on spherical polar and the cubed sphere; the radial momentum budget
  (Cartesian P on a Cartesian mesh) has no unphysical term but the thin share of the cell
  flux (spherical polar, Cartesian) and the primitive recovery's floors (booked). Second order
  with local first-order fallbacks where positivity needs them, all counted (Positivity, below;
  section 2, Properties).

**Equations.** Two-moment grey radiation transport for the radiation energy
density $E$ and flux $\mathbf F$, in the mixed frame: lab-frame moments with
comoving-frame opacities, keeping the $O(v/c)$ terms and the $O(\beta^2)$ terms that are
leading order in dynamic diffusion (Krumholz et al. 2007; the β terms follow Ma et al. 2025,
eqs. 56-57):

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
formal solution of the grey transfer equation $\hat n\cdot\nabla I = \chi(S - I)$ along a
fixed set of directions. One short-characteristics method (sc) serves every mesh: the same
formal solution along each ray segment (the source linear in optical depth; the entering
intensity is the mean over the part of the upwind shell that the cell covers as seen along the ray,
so no light is lost between shells and $I \ge 0$) and the same
boundary rules. Only the order of the
sweep and the direction set follow the mesh: shell by shell on spherical-polar and
cubed-sphere meshes, with a global set (a Gauss-Legendre product set, level-symmetric,
geodesic or HEALPix set), and layer by layer along x1 on Cartesian meshes, with a double-Gauss set about x1, a ring, or the same global set. The source
function is the state's own ($\epsilon\,aT^4 + (1-\epsilon)E$, or an absorption/scattering
split). In moving gas each ray sees the
mixed-frame extinction $\chi\Gamma$ and source $S\,\Gamma^{-4}$, with
$\Gamma = \gamma(1 - \hat n\cdot\boldsymbol\beta)$ of the cell's own
$\boldsymbol\beta = \mathbf v/c$ along the segment, and the scattered part of $S$ takes
the comoving $E_0 = (1 + \beta^2 + \boldsymbol\beta\cdot\mathsf D\boldsymbol\beta)E -
2\boldsymbol\beta\cdot\mathbf F/c$ (Ma et al. 2025). The rays' own energy and momentum
sources are then those of the moment equations, to $O(v/c)$ and $O(\beta^2)$ (in opaque gas
$F \sim \beta cE$, so both parts of $E_0 - E$ are of one order).
Besides $\mathsf D$, the rays give the
half-range fluxes (outgoing and incoming parts of the flux) and the rays' own flux through
each face, which the face fluxes use in optically thin regions.

**Time-dependent rays.** The rays keep their intensities from step to step and solve
$(1/c)\,\partial_t I + \hat n\cdot\nabla I = \chi(S - I)$, second order in time like the moments.
The set is swept once per step, in the second implicit stage, from the intensities of the last two
steps, with the source of the stage's second pass; the first stage takes its closure from a line in time through the last two sweeps. A fresh
run starts from a steady sweep of its start state, a restart from the restart file. Details:
section 5.

**Where the rays start.** The rays are not swept through the whole star. On 3-D
spherical-polar and cubed-sphere meshes (always, except with a reflecting top)
every shell takes a share $s$ of its light from the rays and $1 - s$ from the diffusion limit, and
the sweep starts at the ray cut, 10 optical depths and at least two shells below the lowest
shell with $s > 0$, so that nothing of the start itself reaches a shell with a share. For each shell, $R$ is the largest
$|\nabla S|/(\chi S)$ over all columns, how much the source changes over a mean free path, times
$1 - \tau/20$ in cells of optical depth $\tau$ (0 from 20 on: the flux of such cells is the thick
one anyway). Light carries it to other shells, so $E$ is the largest $R\,e^{-\tau}$ that reaches the
shell. The open top counts as $R = 1$. Then $s = q^2$, $q = (1 - r^2/E^2)/(1 - r^2)$ between 0 and 1, with $r^2$ half the square of
`ray_cut_r` = 0.003: the error left in, of the order of $(1-s)E^2$, is at most `ray_cut_r`$^2$, and
from $E = 1$ on there are only rays. The shares follow the state in every sweep without a jump, also
where a deep region with a steep source appears. (A shell that changed over at once left an error of
first order in time.)

With `ray_cut_err` $= e > 0$ (default $10^{-4}$) one evacuated plume cell does not hold the whole star's cut down. $R$ of a shell is
then the area mean $\langle R^4\rangle^{1/4}$ over its cells and $e^{-\tau}$ the area mean too. The diffusion limit's error
in $K/J$ from the slope of $S$ is at most $0.2R^2$ (measured with dense rays). At a maximum of
$S$ the slope is zero and the error is not: to second order in the free path and in $\beta = v/c$ the
light's $K_{ab}/J - \delta_{ab}/3$ is $\tfrac{2}{15}$ of the traceless part of

$$M = \frac{\nabla\nabla S}{\chi^2 S} + 10\,\beta\beta - \tfrac52(\beta g + g\beta)
- \frac{2}{\chi}(\nabla\beta + \nabla\beta^T),\qquad g = \frac{\nabla S}{\chi S}$$

(the time derivative of $S$ enters at third order only), so a cell's $R^2$ is the larger of the slope's and
$\tfrac23\max|M_{ab} - \delta_{ab}\,\mathrm{tr}M/3|$ ($\nabla\nabla S$ along the three axes), at most $10/3$ ($K/J = 1$
for $1/3$), which is also the open top's. $r^2 = e/0.4$: the part left out, $0.2E^2(1 - s) < 0.4r^2$, stays below $e$
(rms of a shell).
Below the cut
the closure is the diffusion limit of each cell's own $E$ and $\mathbf F$ (the intensity
$J + 3\,\hat n\cdot\mathbf H$ in every direction), whose error there is at most of the order of the
square of that 0.3 %. Outward rays start at the bottom of the swept shells with the diffusion
intensity $S + \mu\,(-dS/d\tau)$; inward rays start at the top with no incoming radiation (or
a bath or a mirror where the boundary asks for one). On a periodic wedge, a ray that leaves
through one side comes back through the other side in the matching direction of the set.
Each build sweeps every direction once: inward rays top-down, then outward rays bottom-up,
one shell at a time. The cut is one shell index for the whole mesh, from one maximum and one
minimum per shell over all columns; with several MeshBlocks along x1 each
level starts at its own cut shell (bitwise to one MeshBlock along x1). Cartesian meshes have no
cut and sweep all cells, layer by layer along x1. The settings are on
[Keys](KEYS.md).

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
repeats rays and moments to convergence; in a run the rays take one time step per step.

**Rotating rays.** A fixed set of directions leaves ray effects: light from a hot spot or a
compact source travels only along the directions of the set, and the closure carries that
pattern. A run may turn the set every `vet_gd_rotate_dt` of physical time (`auto`: the light
crossing time of the domain, or a 16th of the run if that is shorter). The steps are fitted so that
a turn falls on the end of a step, and the stored intensities are interpolated onto the new
directions; nothing is averaged over the sets. A turn changes the closure of a static state by the
pattern of the set, so an envelope at rest is kept less well than with a fixed set (section 2,
Well-balance). The default on every mesh, and in the star decks, is a fixed set
(`vet_gd_rotate_dt = 0`).

**Layout: cell moments, half-range face fluxes.** $E$ and the flux vector $\mathbf F$ live
at cell centres. Each face carries one energy flux, written in $E$; with the weight $w$ of
the kinetic share (a smooth function of the rays' non-locality $\langle|I - S|\rangle/J$) it is
a blend of

- $(1-w)$ times the telegraph flux: a compact diffusion / wave flux,
  $-(c/\chi_f)\,\partial_n(\mathsf D E)$ in the optically thick limit and the wave operator in
  the thin limit (no added dissipation needed), with the advective flux $\mathbf a E$ of
  radiation carried by the gas and the face's flux of the last step as its memory, cut at $cE$
  (a known limit: see Order of accuracy, section 2);
- $w$ times a kinetic (upwind discrete-ordinates) flux from the rays' half ranges,
  $c\,(h^+ E_L + h^- E_R)$, which takes over where the field is anisotropic;
- lagged terms: the off-diagonal stress, and the half ranges tilted so that the kinetic share
  carries the rays' own flux through the face.

The face momentum flux has the same blend,
$\Pi_f = (1-w)\,(\mathsf D_L E_L + \mathsf D_R E_R)/2 + w\,(k^+_L E_L + k^-_R E_R)$, one value
per face. Each cell's $\mathbf F$ follows from its own backward-Euler (or stage) row,
$(\mathbf F - \mathbf F^n)/(c^2 h) + \nabla\cdot\Pi + \chi_T(\mathbf F - \mathbf a E)/c =
\boldsymbol\beta\,(\kappa_P\,aT^4 - \kappa_E E)$, so the radiation momentum changes only by
face fluxes and the exchange with the gas (except the thin share, section 2). After the solve
each face keeps the energy flux that moved $E$.

**A stellar surface on one cell per optical depth** (`ray_slope`, off by default, on in the four production decks). Two rules above treat a
thick cell as isothermal up to its face: the jump of $S$ where a ray meets a thinner cell, and the
thick donor's part of a face's ray flux. That is right for an opaque clump and wrong for a
stratified surface, where $S$ is linear in $\tau$: the rays then carry more light than the solve
(E below J above the surface) and the cell that holds $\tau \sim 1$ feels too little force (7 - 9 % on the
t9 column at the launch grid). With the key a cell keeps its own slope of $S$ up to the face, from
$S - I$ along the ray or from its inner neighbour, and an x1 face (spherical polar, cubed sphere) takes
flux and momentum from the light at the face. Each direction is carried there from the upstream
centre and traced back from the downstream one; the two agree in one dimension at any depth, and
their mean is second order where the light varies sideways. A beam's edge and an opaque cell keep the
upstream value.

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
| linear momentum | the radial budget (spherical polar, cubed sphere) and Cartesian P (Cartesian meshes): every change is a face flux or a named physical source (gravity, the geometric pressure term, the radiation's boundary stress and hoop term, the reference force the hydro's well-balanced background gives) except the thin share of the cell flux (spherical polar, Cartesian), the primitive recovery's floors, the floor-gas cap and `merge_lat_mom = rigid`; booked per step by class with `hydro/p_ledger`; Cartesian P is not a discrete invariant on spherical-polar / cubed-sphere meshes |
| positivity | density by construction; E by the implicit operator and Zalesak limiters, with counted backstops; gas internal energy not by construction (the step is redone, or the radiation pays) |
| well-balance | equilibrium envelopes stay at rest to below 1e-8 of the sound speed |
| order | time: >= 1.9 on the two finest pairs, also with scattering and where the gas-radiation exchange is stiff; one known limit at faces that share the diffusion flux and the rays' flux; space: >= 1.9 in optically thick gas, between 1 and 2 in thin gas |
| radiation-acoustic waves | phase speed and damping right in every trapping regime |
| diffusion limit | the right diffusion coefficient at any cell optical depth (asymptotic preserving) |
| moving media | radiation advected with the gas; comoving diffusion Galilean invariant |
| restart, dt retry | bitwise |
| reproducibility | bitwise across rank counts; across tile layouts with the conditions below |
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
so gas held at the floor neither presses on the star below nor pulls at it. The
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
boundaries change the momentum as physical sources. One scheme term is not exact: on
spherical-polar and Cartesian meshes a thin cell's flux takes the share $w$ of the rays' own
flux (the thin share), whose radial momentum is printed on spherical polar, signed and absolute
(`HRFLUX thin share` lines, verbose >= 1).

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
  stress enters in donor-cell form). Zalesak limiters on the explicit stage increment and on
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

A turn of a rotating ray set is a new angular discretisation, so the closure of the same static
state changes by the set's pattern and the envelope has to settle again. On spherical polar, where
the set turns about the axis of a 2-D envelope, this is an exact symmetry and costs nothing; on the
cubed sphere it leaves velocities of a few 1e-5 of the sound speed.

Test: `wb_sp`, `wb_cs` (max |v|/c_s <= 1e-8 over the run with a fixed set; with a rotating set
1e-8 on spherical polar and 5e-5 on the cubed sphere). With the dynamic reference on four MeshBlock
rows the bounds are 3e-4 and 1e-3.
`wb_cs` withholds the static radiation force and cannot see a spurious one on the cubed
sphere; `shell_force_cs` (the lateral flux balance) does.

### Order of accuracy in space and time

Each test halves the time step, or the cells, several times and compares neighbouring levels. An
order of 2 means that the difference falls by 4 per halving. The bound holds for the finest pair,
and where two numbers are given for the last two pairs.

| test | what is refined | order of E, F_r, T (v) | required |
|---|---|---|---|
| `order_time` | time step 1/128 to 1/2048, spherical shell ("deck D") with moving gas | E 1.90, 1.92, 1.91 from pair to pair | E, F_r >= 1.9 on two pairs, T >= 1.7 |
| `order_time_mixed` | the same with scattering | 2.00, 1.99, 2.01 | >= 1.9 on two pairs |
| `order_time_mid` | the same, cells of 0.25 to 1 optical depths | not recorded | E, F_r >= 1.9 on two pairs |
| `order_steady` | all runs from one shared start | E 2.0 | E >= 1.9 on two pairs, F_r >= 1.9 |
| `order_stiff` | time step, a trapped radiation-acoustic wave with stiff exchange | not recorded | E, v >= 1.9 on two pairs |
| `order_mhd` | time step, a fast wave under `<mhd>`; also stiff, and with Ohmic and ambipolar diffusion | not recorded | >= 1.7 |
| `order_thick` | cells, 10 to 2.5 optical depths each | 2.26, 2.08, 2.20 | >= 1.9 |
| `order_space_mid` | cells, 1 to 0.25 optical depths each | not recorded | >= 1.0 |
| `order_space` | cells and time step together, a linear wave in fairly thin gas (N = 16 to 128) | not recorded | E >= 1.3, v >= 1.7 |

The finest pair of `order_time` differs by 1.65e-6 (E), 3.56e-6 (F_r) and 3.34e-7 (T), relative;
that of `order_space` by 4.1e-2 (E) and 9.8e-3 (v).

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
not the gas's drag or force. (Until 12-17 the cut acted on $F_v^n$ alone. Where it acted step after
step the steady state itself depended on $\Delta t$: 1e-3 of $E$ in the cells at an inner wall, first
order in time; now 1e-14.)

**Thin gas.** A settled shell of 0.025 optical depths per cell converges at 2.1 to 2.2 in $E$ for
$c\,\Delta t/\Delta r$ from 64 to 8 (`order_thin_shell`). Shortly after a pulse of light the order is lower.

The order-in-time tests of the suite give second order. In space it holds where the gas is
optically thick, which is where a star's structure is set. In thin gas a ray enters a cell with the mean intensity over the
part of the upwind shell that the cell covers, and this footprint sets the order.

The time order is that of smooth solutions. Gas set moving at the start (a plume put into a star at
rest) has an initial layer of a few seconds that the steps do not resolve: the part of the velocity
error common to a shell is then first order near the photosphere (at most 6 cm/s at steps of 22 s), and
second order when the run starts 3 steps later. A start out of equilibrium, for example the steady
start in gas held at a fixed temperature, adds a first-order transient; `order_steady` avoids it
with one shared start state.

Where the exchange of energy between gas and radiation is stiff, the two-stage scheme alone would
fall to first order. The exchange is therefore taken with a limited slope, which keeps the second
order (always on; test `order_stiff`).

**The reference-force work (`force_reference = wb_level`, `force_reference_work = split`) is
paid by the stiff gas-radiation pair.**
Where the exchange is stiff, gas and radiation are one reservoir: the gas eint pays the share
sigma = 1 - exp(-dt c kappa_P rho (1 + 4 E/eint)) of the work explicitly in the hydro
stages, and E pays the rest through the stage solves, so the total energy stays exact. The
eint share is capped at eint/2 (the rest from E; counted in `CLEAN STIFFWORK`, 0 on the
production decks, where sigma >= 0.99 in every work cell). Paying all of the work from E is
first order in time: rho, v, eint and E of a star column then converge at order 1.0 in the
radiation-dominated band, and at 2 with the split. Every placement of the work through E
alone that was tried (Patankar or plain source, stage-consistent shares, a decrement after
the exchange root, `full`, a time-centred velocity) is first order.

### Radiation-acoustic waves in every trapping regime

A small sound wave in gas + radiation is damped by the radiation and, where the radiation is
trapped, travels at the mixture sound speed. The scheme reproduces the analytic root of the
linear gas + moment system (with its own closure and exchange) from the free-streaming
($x = 0.01$) through the intermediate ($x = 0.1$, 1) to the trapped limit ($x = 100$), at
cfl 0.3 and the larger dt that `rad_signal_speed_diff` gives in thin gas (2.7 x at $x = 0.01$).

Test: `radwave` (phase speed within 3e-3, damping within 5e-3 per radian, no growth).

### Closure accuracy: beams, shadows, emitting bodies, non-LTE atmospheres

The Eddington tensor and the thin-limit face fluxes come from the rays, so radiation that is
far from isotropic keeps its direction: crossing beams pass through each other, a beam
behind an opaque cloud leaves a sharp shadow, and the field around an emitting cylinder
follows exact transport (an M1 closure merges crossing beams and fills shadows). Each beam
of the test, 4 cells wide, stays straight at its angle but carries 1.19 x the exact energy
(the cap of the streaming share at its edges), while its energy flux equals the injected flux to 6e-8. Around
the cylinder E, the energy flux and the face momentum F are within 0.9 %, 1.2 % and 1.3 % of exact
transport (L1 outside the cylinder).

Test: `idort_beams` (L1 of E and the beam energy within 5 % of 0.1777 and 1.194), `idort_shadow`,
`idort_shadow_gl` (L1
0.014 and 0.013), `idort_cylinder` (L1 outside: E and energy flux within 5 % of 0.0092 and 0.0117,
F <= 0.0125), `nlte_eps1e-1`, `nlte_eps1e-4` (J
against exact transport, L1 1e-4 and 1.3e-3); `idort_beams_mb` (4 MeshBlocks: identical in
tile mode); `shadow` (a clump lit by an isotropic bath: 0.6 % of the unshadowed radiation is
left in the geometric umbra behind it, bound 2 %; regions whose sight lines miss the clump
unchanged to 2 %).

Limitation (curved meshes): a ray's last step comes from the next shell inward, and a ray
nearly tangent to that shell crosses 2-3 lateral cells on it; its intensity is built from
the opacity and emission at the two ends only, so lateral structure one or two cells wide
in between is missed. Next to a hot clump a cell wide, E is 9.6 % low on spherical polar and
5.1 % low on the cubed sphere, fading within a few cells; Cartesian meshes have no such
chords. Stellar envelopes vary smoothly sideways, and sampling the chord (+7.5 to +89 %
per cycle) left E outside the photosphere unchanged, so the rays keep the two-point step.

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

The equations are mixed frame with the $O(v/c)$ and dynamic-diffusion $O(\beta^2)$ terms,
and the face flux includes the advective flux of radiation carried by the gas, so radiation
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

An opaque cell beside thin gas radiates from its surface, where E is lower than at its centre
by the flux through the half cell. With `face_surface = true` the thin share of a face's
energy flux takes this surface E, from each half cell's steady flux with the gas's advection,
and the face pressure takes the same E, so that the cell's force stays $\chi F/c$. The change
of E inside the cell over the step comes from its own row without transport, limited so that
the right-hand side stays positive. The correction is weighted by how opaque one cell and how
thin the other is and vanishes between equal cells. `face_donor_both = true` weighs the two
cells of a face by their half ranges of rays instead of choosing the donor by the sign of the
net flux. Both are off by default. Test:
`face_surface`.

`face_in = true` (off by default, on in the four production decks) corrects the light that a *thin*
cell sends into a thick neighbour. Without it the neighbour receives the mean intensity at the thin cell's centre.
But some of those rays entered the thin cell through a side that it shares with another thick cell,
as in the corner of a staircase that a curved opaque body makes on the grid, and they carry that
cell's source, not the centre value. With `face_in` these rays are followed to the face:

$$
H_f = H_{\rm thin} + C_f \sum_d w_d\,\mu_d \sum_b p_b\,C_b\,(S_b - I_d),
$$

with $p_b$ the share of the face that direction $d$ reaches through side $b$, $S_b$ the source of the
thick cell there, and $C$ a smooth contrast that is 0 between cells of equal depth and 1 for a thick
cell beside a thin one. Nothing changes in a laterally uniform medium. Total radiation energy of two
glowing opaque spheres in 3-D, over the exact value (run on GPUs):

| optical depth per cell | without | with `face_in` |
|---|---|---|
| 15.6 | 1.105 | 1.002 |
| 1560 | 1.129 | 1.026 |

The correction enters the face flux as a source, the light that crosses the thin cell, and not as a
share of the cell's own energy; so it is second order in time (test `order_face_in`, beside an opaque
sphere: 1.98, 1.99, 1.99 from 32 to 512 steps). The key costs 6 more numbers per cell in the closure
and in each of its three stored copies. The correction is in the restart file, and a restart may
switch it on or off.

On the cubed sphere the cell centres are skewed about a lateral
face: only the normal pressure's drop, the one in the face's energy flux, goes by depth, the
rest of the stress is the plain mean; at a panel seam the stress is moved along the seam from
the middle of the two centres to the face's centre. Known limit: where layers 3 or 10 times
as dense cross a seam, the force on the dense cells next to it is still off by up to 6 to 10 %
and on light ones by up to 34 %, no less on a finer mesh (16 and 32 cells
a panel edge). Weighing the shift by the cells' optical depths along the seam does not help.
With `ray_trk_sf` the lateral stress at a seam face comes from the cells on both sides of the
edge, by the share of the light that crosses the two half cells, and is moved along the seam in the
same way; both panels use one number. (The other form extrapolates in the panel and limits that where
$E^n$ is rough; the limit can come and go from step to step.)
Tests: `x1_force`, `lat_force`, `lat_force_cs`.

Test: `advect_pulse` (a diffusing pulse advected at v against the same pulse at rest shifted by
v t: L1 <= 3e-3, measured 8e-4), `advect_uniform` (a uniform medium at 0.01 c: T changes by
<= 1e-5, measured 5e-10).

### Phi mirror symmetry on wedges

The ray set must map onto itself under the phi-wall mirrors of the wedge and, at a theta
seam, under the equatorial mirror. On a 3-D spherical-polar wedge the set is therefore
turned to have a mirror plane on the wedge centre, the two walls' maps are mirror images, and
the seam face is computed in both frames, for any wedge width (a set turning about z needs a
wedge of whole azimuthal periods of the set). A mirror-symmetric state then
has a wedge-mean $F_\phi$ of zero to round-off. On a theta-periodic wedge the theta seam face is
likewise computed from both sides, its other side being the exact equatorial mirror of this
side, which removes the one-frame seam face's net $F_\theta$; the wedge must be centred on the
equator and the set mirror-symmetric about it (FATAL otherwise). Both forms are always on where
they apply.
The fluid's theta wrap face is one face as well, as a cubed-sphere seam: each side records its
own reconstructed face state, the two are exchanged, and both sides solve the same Riemann
problem (hydro and `<mhd>`; under `<mhd>` also the face's B.n, and the wrap's corner EMFs from
the same face stores on both sides). On a uniform theta grid symmetric about the equator the
two copies of the wrap face take one area (`ThetaFaceMirror`). So mass and energy telescope
through the wrap (the `<mhd>` star's axial seed field lost
1.7e-14 of the energy per step there before).

Test: `wedge_sym` (a spherically symmetric shell on 20, 3.7 and 7.3 deg wedges:
$|\sum F_\phi|/\sum|F_r| \le 10^{-8}$; the shell made theta-periodic: the mean $F_\theta$ is
<= 1e-8 of $\sum|F_r|$ after 8 cycles, also with a set turning about z; a set without the
equatorial mirror stops with the FATAL).

### Restart and dt retry: bitwise

The restart file carries the full scheme state (stage slope, cell and face fluxes, the rays'
intensities, closure history, ray cut, ledger), so N steps straight and N/2 steps, a restart and N/2 more are identical.
A dt retry restores a full cycle checkpoint, so a retry at the same dt repeats the step
exactly. Limit: where the rejected attempt raised the ray cut by more than 2 `ray_cut_pad` (32)
shells, the old light of the shells it dropped is gone; if the retry sweeps them, they start from
the steady value. The restart file also records every key, and a restart uses the recorded value
(see the restart rule in [KEYS.md](KEYS.md)).

Test: `restart_sp`, `restart_cs`, `dt_retry` (difference 0).

### Reproducibility

- **Same binary, same layout:** bitwise from run to run.
- **MPI rank count:** bitwise (dumps, restart files, `hydro.hst`, `user.hst`). With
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
also splits theta across the ray walls: bounded at 1e-8); on the cubed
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
`ng` with 0), interior plus the rays' lateral band (`vgd_i`: each shell's slab, depth
`wi(i)`, sides `sb`; `vgd_cs`: the depth `ScBandFillDepth` fills), or only the shells or
layers a sweep wrote (`vgd_tds`, I^n: the stored shells from `vgd_tdb0`, the block's own
nx2 x nx3, no band). Rules for new code:

1. **A new stored array states its valid range** in the comment at its declaration, and its
   filler fills exactly that range (or the comment names what is left and why nobody
   reads it).
2. **Paired stencil reads share one validity decision.** Two quantities read at the same
   stencil point and combined in one formula (light and its memory at a ray foot, a
   face's left and right states, a value and the weight it is differenced against) take
   the same stencil, the same weights and the same fallback: if one of them is missing at
   a corner, both fall back together. A fallback taken by one and not the other is a
   layout-dependent operator (the 12-20 TD foot memory: I at the foot bilinear over the
   band, I^n with no band falling back to the column cell at block edges; SDIRK2's stage
   extrapolation grew the mismatch into a transverse mode at N >= 256).
3. **No silent fallback at a block edge.** A bounds test that returns a stand-in (-1, 0,
   the own cell, a clamped index) is legal only at a physical boundary or where the
   stand-in is the same on every layout; a read that can fall off a block's valid range
   for some layout is a missing band, not a case for a fallback.

Test: `geo_poison_{cart,sp,cs,lay}`. With `<rad_vet>/dbg_poison = nan | big` (test only,
read when named, nothing changes without it) every slot outside a valid range is poisoned
after each fill: the ghosts an exchange must fill (they stay poisoned where it does not),
those past the depth it declares, the rays' band slots before each sweep and the
out-of-slab slot. A poisoned run must equal the unpoisoned one bitwise (NaN, and 1e300
for reads an `fmax` floor would swallow), on blocks split across x2 and x3, blocks smaller
than the band, 4 ranks and 2:1 layers. Every test also fails on any out-of-slab ray access
(the end-of-run count, all ranks).

### Cartesian, spherical-polar and cubed-sphere meshes, one implementation

The face and cell kernels are written once in terms of cell volumes, face areas,
centre-to-centre distances and each cell's local orthonormal frame, which each mesh supplies
(the exact AthenaK volumes and areas on curved meshes). Supported: Cartesian 2-D and 3-D,
spherical polar 2-D (axisymmetric) and 3-D (wedges, full sphere (not tested, below); radial
stretching allowed) and the cubed sphere. The mesh may have layers along x1
(section 3) but no `<mesh_refinement>` (FATAL).

One sc method: the rays are one shell sweep on every mesh (`rays/sc_sph_sweep.cpp`). On a
Cartesian mesh x1 plays r: the shells are the x1 layers, each direction's foot is a constant
offset, the wall maps are identities, and the face sums are made in the
sweep (the x1 face crossing of each segment, the foot shift across the lateral faces); the
cubed sphere has its own shell kernel on the same core (`rays/sc_cs_sweep.cpp`).
Tests: the `*_sp` and `*_cs` variants above; `order_space` on a Cartesian mesh.

### In the code but not tested

The suite covers the following in part or not at all: the last column says what is tested. The
attached cells (section 4) have no test of their own.

| feature | state | what is tested instead |
|---|---|---|
| spherical polar with the poles (full sphere, `<mesh>/use_polar_boundary`) under the rays | accepted, not tested | wedges clear of the poles; the full sphere on the cubed sphere (`*_cs`) |
| stretched theta (`<mesh>/use_grid_stretch_theta`, `theta_plateau`) under the rays | accepted, not tested | uniform theta; radial stretching in the star decks |
| several MeshBlocks along x1 under the rays | spherical-polar wedges: the levels are swept in turn from the boundary shell handed on (`ScX1Hand`); the first build's intensities and closure are bitwise those of one MeshBlock along x1 (1, 2, 4 levels, 1, 2, 4 ranks), also with the ray cut (`ScCutSet`: each level from its own cut); tile mode needs tiles of the MeshBlock's lateral size; the solve (multigrid tiles, line solves, Krylov partials per MeshBlock) differs at its tolerance. The full sphere sweeps the same way (the band through both poles). On wedges the exact halo lists, the raw global band and the band ring serve every level (bitwise to the ring off, 1, 2, 4, 8 ranks). The cubed sphere: the same level sweep on the dense band (no compact lists, no band ring) | `x1_blocks_sp` (ranks and restart bitwise, the difference to one MeshBlock reported); `x1_blocks_cs` (1 and 2 MeshBlocks along x1 with `layout_tile_x1`, 1, 2, 4 ranks and restart: bitwise) |
| several MeshBlocks along x1 on a Cartesian mesh (the slab) | the levels swept in turn as on wedges (`ScX1Hand`), the face sums of the boundary shells handed on (`ScSlabFaceX1`); x1 periodic: every pass from the periodic image handed over the wrap links (the other end's exit shells to the end levels' x1 ghosts); the geometry and the shadow gas by the cell's mesh index; bitwise to one MeshBlock with `layout_tile_x1` | `x1_blocks_cart` (open shadow and periodic radwave: 1 / 2 / 4 MeshBlocks and 2 ranks bitwise) |
| `star_vet` (and its drive) with several MeshBlocks along x1 | spherical-polar wedges: the problem generator works on the global radial column (`x1rows::Column`, index i + nx1 lx1): the IC grid and its fine-grid margins, the balanced IC march, the thin-atmosphere module force, the frozen and adaptive MLT faces, the equilibrium start, the drive's shells, potential and face sums (exact, `repro::HistSums`); the history picks its faces by global x1 index (each face once); the radial faces and centres come from the global x1 index under `<mesh>/layout_invariant` (spherical polar and cubed sphere); with `layout_tile_x1` bitwise to one MeshBlock along x1 (1, 2, 4 MeshBlocks, 1, 2, 4 ranks, restarts at cycle 0 and later: the tiny BSG, `star_small` and the RSG deck on a wedge); the cubed sphere keeps one MeshBlock along x1 (rad_vet), the drive and `mlt_closure = adaptive` need `layout_invariant`, `star_strip_bg` one MeshBlock along x1 (FATAL otherwise) | `x1_blocks_star` (2 MeshBlocks along x1 vs 1, 2 ranks, restart; the drive's ledger on) |
| radiation with MHD (`<mhd>` in place of `<hydro>`; `RadiationVet::EmagBuild` takes \|B\|^2/2 out of the gas energy) | accepted with the SDIRK2 stages of the stars (the stage-1 solve takes the field B^n + g (B* - B^n) through \|B\|^2/2, B* and the flux state's EMFs take the stage-2 CT update with the Heun weights; second order also where the exchange is stiff and with Ohmic and ambipolar diffusion explicit in the stages, `order_mhd`), tested on small boxes and shells of the three geometries with Ohmic and ambipolar diffusion, ideal and general EOS (`mhd_vet`, `mhd_geneos`, `mhd_equil`), linear waves (`mhd_radwave_sc`) and well-balanced envelopes (`mhd_wb`: a field's own J x B truncation is not withheld), a star only as a short test (star_vet on spherical polar with a weak seed field, smallest beta 1e5; `dfloor_flux_limit`, `floorcap_rho`, `dt_floor_courant` and the signal-speed taper as under `<hydro>`, `merge_lat_rc` FATAL), not with super-time-stepping; `<hydro>` and `<mhd>` together are FATAL | hydrodynamics only |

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
- **The rays** sweep the layers one after the other along x1, inward and then outward. At an
  interface the last shell of one layer is handed to the next. Each interface has its own table of
  how the cells of one side cover those of the other as seen along a ray, so no light is lost
  or counted twice (to 1e-13 per shell and direction, test `ray_foot_layers`).

**The bsg deck** (all values from the deck; 64^3 cells per MeshBlock):

```
nx1 = 320                         # 5 rows of 64 cells
layer_f    = 2:1:2                # lateral coarsening of each layer, from x1min up
layer_rows = 1:2:2                # MeshBlock rows of each layer
layer_x1   = 2.43495e12:3.82635e12   # the two interfaces: 35 and 55 Rsun
layer_order = column              # a rank's MeshBlocks span all rows of its columns
```

| layer | r [Rsun] | rows x 64 = cells along r | dr [Rsun] | lateral cells over 60 x 60 deg | MeshBlocks |
|---|---|---|---|---|---|
| 1 | 20-35 | 1 x 64 = 64 | 0.234 | 128 x 128 (`f` = 2) | 1 x 4 = 4 |
| 2 | 35-55 | 2 x 64 = 128 | 0.156 | 256 x 256 (`f` = 1) | 2 x 16 = 32 |
| 3 | 55-80 | 2 x 64 = 128 | 0.195 | 128 x 128 (`f` = 2) | 2 x 4 = 8 |

A row count thus sets how finely a layer is cut along r: `layer_rows` gives each layer its own
uniform dr, with any ratio between layers (1.5 and 1.25 here). The 44 MeshBlocks hold 11.5
million cells, against 21.0 million for the same rows at full angles. Without `layer_rows` the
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

With several MeshBlocks along x1, as here, `mesh/layout_tile_x1` must be named (64 in the deck).
Attached cells (section 4) can be a layer of their own: `layer_rows = 1:...`, `x1_head_n` = the
MeshBlock's nx1 and the first `layer_x1` = `x1min`.

**Tests.** `layer_rays` (restart bitwise), `ray_foot_layers` (light and uniform field across
2:1 faces, 1 and 4 ranks and restart bitwise), `layer_face` (the radiation moves with the gas's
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
cell c therefore takes its slope from the interior neighbour n alone. The gradient is measured
twice, once against the background walked from the wall cell ($b_c$) and once against the one
walked from the neighbour ($b_n$), and averaged:

$$
s = \frac{1}{2}\left[\frac{q_n - b_c(r_n)}{\Delta r} + \frac{b_n(r_c) - q_c}{\Delta r}\right].
$$

Both views see a real deviation alike. The error of the two background walks enters them with
opposite signs and cancels to leading order. There is no limiter, because it would clip the
smooth extremum that every wave has at a closed wall. In a pulse test against closed walls the
error of the wall cell falls at order 2.0, against 1.2 with a limited slope.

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

**Inside or attached.** In bsg the layer lies inside the star's own grid. The other three stars
need their grid for the star itself, so cells are attached *below* the original inner face:

- `mesh/x1_head_n` cells of total depth `mesh/x1_head_d` [cm]. Their widths grow downward by a
  constant factor. `x1min` keeps its meaning, and every face at and above it is unchanged to the
  last bit. `mesh/nx1` and `meshblock/nx1` count the star's cells plus the attached ones.
- `problem/star_damp_head = true` puts the damping layer exactly into the attached cells.
- `hydro/merge_lat_rc` = `x1min` merges the gas sideways in the attached cells, by
  `merge_lat_f`. Their smaller radius would otherwise cut the time step.

| deck | where | cells | depth | dr, top to bottom [cm] | `star_damp_n` [1/s] | `star_damp_gmax` | `merge_lat_f` |
|---|---|---|---|---|---|---|---|
| bsg | inside | the lowest 28 of 320 | 4.59e11 cm = 1.5 $\lambda_g$ | 1.63e10 | 3.0e-5 | 1 | none (coarse layer) |
| t9l62 | attached | 23 + 512 | 5.56e11 cm = 1.5 $\lambda_g$ | 1.2e10 - 4.2e10 | 2.17e-5 | 3 | 2 |
| m35mms | attached | 44 + 336 | 2.23e11 cm = 1.5 $\lambda_g$ | 9.7e8 - 1.4e10 | 1.21e-4 | 3 | 4 |
| m35zams | attached | 40 + 384 | 4.0e10 cm = 1.5 $\lambda_g$ at $l$ = 64 | 2.4e8 - 2.6e9 | 3.74e-4 | 3 | 2 |

The depths of the first three are counted at $l$ = 16. The wedge of m35zams is only 0.064 rad
(3.7 deg) wide, and on its periodic sides no wave longer than the wedge fits: the lowest degree is
$l \approx 2\pi/0.064$ = 98. Its layer is therefore made for shorter waves. It is 1.5 $\lambda_g$
deep at $l$ = 64 and 2.3 $\lambda_g$ at $l$ = 98 (it would be 0.38 $\lambda_g$ at $l$ = 16, which
the wedge cannot hold).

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
wave. bsg therefore takes $g_{\max}$ = 1. (The run without a layer had not yet reached its
final value.) The value for the other three decks, 3, has not been
measured in this way.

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

(* with one round of the start's balance instead of three.) H_p/3 is a working rule, not a
threshold: m35zams meets it with 21 cells and runs with 40. Look at the largest speed over *all*
attached cells, not at the wall cell alone; with 10 cells on t9 the wall cell moved at 12 cm/s
and the second cell at 856.

**Why the rays skip the attached cells.** They are very opaque, so the closure there is the
diffusion limit anyway (section 1, where the rays start). The ray cut gets a fixed lower bound
of `x1_head_n` + `ray_cut_pad` cells. Below it there are no ray arrays and no ray tables, which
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
   with a net force of 1.6e-2 g, with this key 7e-5 g. `star_ic_balance_ghost = true` (t9 and the
   two m35 decks) lets the ghost cells follow, which balances the first face above the wall.
2. `star_ic_equil = true`: the radiation is relaxed in the given gas, its force on every cell is
   measured, and the density is integrated again from the wall outward against this force. The decks
   do three rounds (`star_ic_equil_maxit = 3`; t9l62 and bsg eight) and end on an integration
   (`star_ic_equil_last_march = true`). `star_ic_equil_accel = true` holds the measured
   acceleration and not the force per volume, which matters in the optically thin top.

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
- No test of the suite covers `x1_head_*` or `star_damp_*`. The absorption was measured for one wave
  in one star, with the gas alone.
- The layer takes out momentum and angular momentum. Their loss is not written to the $L_z$
  ledger; with `hydro/p_ledger` it appears in the class `gap`.
- `star_damp_n` is a fixed number from the start column. It does not follow the star.
- `star_damp_*` and `merge_lat_rc` work with `<hydro>` only (FATAL with `<mhd>`).

## 5. Time-dependent rays

**The problem.** In optically thin gas light needs time to cross a cell, and the moments $E$ and
$\mathbf F$ know this: their equations have time derivatives. If the Eddington tensor came from
rays of a *steady* state, the closure would react at once where the moments react with a delay, and
the step would be first order in time at best. So the rays carry the time derivative too.

**One step of one ray.** Each direction $\hat n$ solves

$$
\frac1c\,\frac{\partial I}{\partial t} + \hat n\cdot\nabla I = \chi\,(S - I).
$$

Replace the time derivative by $q\,(I - I_*)$, where $I_*$ is a known combination of old
intensities and $q = a_0/(c\,\Delta t)$. Along the segment of length $\Delta s$ that ends in a cell,
the steady short characteristic gives $I_{\rm sc}$ (source linear in optical depth, entering
intensity averaged over the upwind cells the ray covers). The time-dependent result is

$$
I = \frac{I_{\rm sc} + q\,l\,I_*}{1 + q\,l},\qquad
l = \frac{1 - e^{-\chi\,\Delta s}}{\chi}.
$$

It is a weighted mean, so $I \ge 0$ always. For $\Delta t\to\infty$ it is the steady ray; in an
opaque cell $l\to1/\chi$ and the old intensity loses its weight. It costs one more multiplication
per cell and direction than a steady ray, plus the memory for $I_*$.

**One sweep per step, second order.** A step has two implicit stages (SDIRK2), and each needs a
closure at its own time: $t^n + \gamma\Delta t$ with $\gamma = 1 - 1/\sqrt2$, and $t^{n+1}$.

| stage | closure from | rays swept |
|---|---|---|
| 1 | a straight line in time through the ray moments of the last two steps, at $t^n$ and $t^{n-1}$, extended to $t^n + \gamma\Delta t$ | no |
| 2 | the rays themselves, swept once with the stage's first iterate of $E$, $T$ and $\mathbf F$, from $I^n$ and $I^{n-1}$ | once |

The first iterate of stage 2 is solved with the same line, extended to $t^{n+1}$, because its $E$
and $\mathbf F$ are the source of the sweep.

The thermal part of that source, $\kappa_P aT^4 - \kappa_E E$, is the small difference of two large
terms where $\kappa_P \gg \chi$ (2000 times at a giant's photosphere). The $T$ of the iterate
balances the gas row at the flux and the opacities of the pass before, so with the new ones it
leaves a false remainder of that size in $S$: $E$ and $T$ of an evolved star's photosphere (t9)
swung with a period of a few steps. With the key the source takes the $T$ that balances this stage's gas row at
the sweep's own $E$, $\mathbf F$ and opacities, $e(T) + \gamma\Delta t\,c\kappa_P aT^4 = e_* +
\gamma\Delta t\,c\kappa_E E$, one scalar root a cell (`ray_gas_root`, the
default; `false` keeps the iterate's own $T$). $e_*$ is the gas energy the stage starts from with the heat of the rest of the row; a merged lateral group has
one root. $T$ of the gas itself is that of the implicit solve as before.

The sweep of stage 2 is a BDF2 step, which is second order and needs two old levels. With
$w = \Delta t/\Delta t_{\rm old}$ the ratio of this and the last time step,

$$
a_0 = \frac{1 + 2w}{1 + w},\qquad
I_* = \frac{1}{a_0}\left[(1 + w)\,I^n - \frac{w^2}{1 + w}\,I^{n-1}\right].
$$

$I_*$ is set to 0 where it would be negative. The moments of this sweep are the closure of stage
2 and, one step later, the newest point of the line for stage 1. When the step is accepted the
swept intensities become $I^{n+1}$ and $I^n$ becomes the older level. A step that is retried
never overwrites them.

The line in stage 1 has two safeguards. It reaches at most 2 step lengths ahead (the most the
time step may grow at once, so a step after a retry is one as any other), else the newest
moments are held. Where the extended moments are not possible for any positive intensity, its
slope is halved, shell by shell, until they are.

**Start.** The first sweep of a fresh run is steady and gives $I^0$. The first step is a
backward-Euler step, redone with the closure of its own end state until that settles (at most 20
times). As long as the two old levels or the two old moment sets are missing, and for the two
steps around a turn of a rotating ray set, both stages sweep ($q = 1/(c\,\gamma\,\Delta t)$,
each from its own stage vector).

**Where the rays are cut.** In opaque gas $I$ is known: it is the diffusion limit. So the sweep
starts at a shell some way below the photosphere (section 1). The stored intensities cover the
shells above the cut plus a margin of `ray_cut_pad` = 16 shells, within which the cut moves
without a new layout of the arrays. A shell the sweep has not
reached before starts from its source function.

**What is kept, and where.**

| array | size per cell | where |
|---|---|---|
| $I^n$ | one number per direction (126 in the decks) | GPU |
| $I^{n-1}$ | the same | `rays_td_old = device` (default): GPU, and a third array for $I_*$ during the sweep; `host`: $I_*$ overwrites $I^{n-1}$ on the GPU and a copy in the host's memory serves a retry |
| ray moments of three times | a few tens of numbers per time | GPU |
| checkpoint for a retried step | the gas and radiation state, not the intensities | `time/dt_retry_host = false` (default): GPU; `true`: host |

Both host keys give the same bits. They move memory off the GPU at the price of copies, which run in
pieces behind the kernels. The four production decks keep everything on the GPU: with the 5-byte
rays (section 6)
they fit, and t9l62 is 2 % faster that way.

**Restart.** The restart file holds $I^n$ and $I^{n-1}$ for the stored shells, the time of
$I^{n-1}$, the ray set they belong to, the last two moment sets with their times, and the ray cut
with its counters. A restarted run therefore takes the same single sweep in its first step and
continues bit for bit (`restart_sp`, `restart_cs`). The intensities are most of the file.

**Keys.** None for the one build (the form described here; `closure_builds` and `closure_one`
were removed); `rays_td_init`; `rays_td_old`; `ray_cut_*`. The production decks name only `rays_td_old`.

**Tests.** `order_time`, `order_time_mixed`, `order_time_mid` and `order_steady` (order in
time, section 2), `restart_*`, `dt_retry`, `rot_restart` (a turning set), `ray_foot_cut` (a moving
cut).

**Limits.**
- The order in time is that of smooth solutions. A start far from equilibrium shows a first-order
  transient; `order_steady` starts all its runs from one shared state for that reason.
- The memory of two to three full sets of intensities dominates a star's GPU memory.
- The intensities are stored on the directions of the set. When a rotating set turns, they are
  interpolated onto the new directions.

## 6. Mixed precision: the build with smaller rays

**The problem.** Two sets of 126 intensities per cell are most of the memory and of the restart
file. Storing them in single precision (4 bytes instead of 8) would halve that, but it breaks
the second order in time.

**Why plain floats fail.** The time derivative is a small difference of large numbers. As the time
step shrinks, the change of $I$ in one step falls towards the last digit of a float (6e-8
relative). In a slowly changing star the lost digits are not random: the same cell is rounded in
the same direction step after step, so the errors add up, and there are more steps when the steps
are smaller. The error then stops falling, or grows, where second order should make it four times
smaller per halving. Measured on deck D, order of the finest pair of `order_time` (time step 1/128
to 1/2048) in E, F and T:

| storage | E | F | T |
|---|---|---|---|
| double | 1.91 | 1.96 | 1.97 |
| 5 bytes (`Athena_VET_RAY_FLOAT=ON`) | 1.91 | 1.96 | 1.97 |
| plain float throughout (a trial, not in the code) | 1.07 | 0.14 | 1.50 |

**The 5-byte form (`PackReal`).** A float has 8 bits for the exponent and 23 for the mantissa. A
fifth byte makes that 31 bits: the same range as a float, but a relative rounding error of 2.3e-10
in place of 6e-8. The value is unpacked to a double before any arithmetic and packed again once when
it is stored.

| | `Athena_VET_RAY_FLOAT=OFF` (default) | `=ON` |
|---|---|---|
| gas, $E$, $\mathbf F$, the linear solve | double | double |
| the sweep (all intensities while it runs) and the closure of the stage | double | double |
| $I^n$, $I^{n-1}$, $I_*$ between sweeps | double | 5 bytes |
| ray moments kept for the line in time | double | float |
| the restart file | all double | intensities 5 bytes, kept moments float, the rest double |

The moments may be floats because they only set the slope of the stage-1 line. The sweep itself
must stay double: with rounded sweep intensities the first closure of the star decks did not settle.

**Accuracy.** Against the double build, over 40 steps of narrower wedges of two star decks (without
attached cells), the largest relative difference was 1.3e-7 in `L_int` and 8e-7 in `L_top` for
t9l62, and 1.1e-5 and 1.3e-5 for bsg. For bsg that is the size of any rounding change: the double
build with fused multiply-add differs from itself by 1.1e-5 and 1.4e-5. No longer comparison has been
made.

**Memory, speed and file size.** The whole t9l62 star on 4 H200, 12 steps of a fresh start, without
`face_in`:

| build | host keys (section 5) | s per step | peak per GPU |
|---|---|---|---|
| an earlier double build | on | 2.66 | 107873 MiB = 105.3 GiB |
| double | on | 2.26 | 104381 MiB = 101.9 GiB |
| `ON` | on | 2.27 | 85007 MiB = 83.0 GiB |
| `ON` | off | 2.23 | 98467 MiB = 96.2 GiB |

An evolved star needs more, because more shells are swept. At step 12 the `ON` build agreed with the
double one to 8e-8 in `L_top` and 1e-7 in `L_int`, and a restart of it was bitwise.

The restart file of the `ON` run was 108 GB after 6 steps. A file of an earlier double run of this
star had 198 GB. Files can also be packed
without loss (`<output>/compress = true`). On two evolved pieces of the star:

| file | size over the plain double file |
|---|---|
| double, packed | 0.69-0.70 |
| `ON`, packed | 0.41 (0.61 of the plain `ON` file) |

**The production launch uses `ON`**, with the host keys off in all four decks.

**What cannot be mixed.** Choose the build at the start of a run and keep it.
- A file written by the `ON` build is exact for it, so its restarts are bitwise. The double
  build of the same code can read it and goes on in double, no longer bitwise.
- Do not continue a double run with the `ON` build. The code does not refuse the file, but it
  rounds the intensities when it loads them, so the run is not a continuation of the double one.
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
