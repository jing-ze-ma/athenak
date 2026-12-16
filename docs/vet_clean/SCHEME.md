# The VET radiation scheme: method and properties

This page describes the default grey radiation scheme for implicit transport (keys:
[Keys](KEYS.md)). It stays at the level of the method and its properties. The tests named below
are those of the test suite (see [Tests](../../tests/vet_clean/README.md) for the decks and the
exact criteria).

## 1. The method in brief

One time step: the hydrodynamics is explicit, the radiation and its exchange with the gas are implicit in two
stages. A step whose stage fails is done again with one implicit solve, and a step that still fails is taken
again at a smaller size. The step is drawn under Code map (section 3).

### Features

- **Second order in time and space.** Measured orders of the finest pair: 1.8 in time, 1.9-2.3
  for cells and time step refined together, and 2 also where the gas-radiation exchange is stiff
  (tests `order_time`, `order_space`, `order_stiff`, `order_mhd`; section 2, Properties;
  worked examples in [Notebooks](../../tests/vet_clean/notebooks/README.md)). The implicit discrete-ordinates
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
  48-84 times faster in wall time than the Athena++ CPU runs of the same three stars, which
  differ in hardware, angles and cells ([performance page](PERFORMANCE.md)). A two-stage step
  costs two ray sweeps; the implicit solve takes 53-73 % of a cycle, the rays 15-38 %. Maps and
  movies of the runs: the Gallery page of the documentation site.
- **Iterations per step.** A step has two implicit stages. In the four star runs a stage takes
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
formal solution along each ray segment (the source linear in optical depth, upwind values
interpolated from the neighbouring cells, bounded by their values, so $I \ge 0$) and the same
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

**Time-dependent rays.** The rays keep their intensities $I^n$ from step to step and solve
$(1/c)\,\partial_t I + \hat n\cdot\nabla I = \chi(S - I)$ with the moments' time
integrator: each point of a sweep takes the backward-Euler (or SDIRK2 stage) update
$I = (I_{\rm sc} + q\,l\,I^n)/(1 + q\,l)$, $q = 1/(c\,\gamma\,\Delta t)$ ($\gamma = 1$ for
backward Euler), $l = (1 - e^{-\chi\,ds})/\chi$ over a segment of length $ds$ and $I_{\rm sc}$
the segment's steady solution; the SDIRK2 stage 2 starts from the stage vector instead of
$I^n$. A fresh run starts from a static
sweep of its start state ($I^0$); a restart reads $I^n$ from the restart file. A two-stage
step sweeps the rays twice: stage 1 at the first iterate of the stage-1 solve, and, once the
step is accepted, the rays' own stage 2. The stage-2 solve takes its closure from a line in
time through the stage-1 moments of this and the last step, with no sweep of its own.

**Where the rays start.** The rays are not swept through the whole star. On 3-D
spherical-polar and cubed-sphere meshes (always, except with a reflecting top)
the sweep starts at a shell chosen automatically, the ray cut: in each column, the lowest cell
that is thinner than one optical depth or where the source function changes by 0.3 % or more per
optical depth, then 10 optical depths deeper; the deepest cut of all columns is used. The cut
moves down at once and up only after 10 ray builds, and restart files keep it. Below the cut
the closure is the diffusion limit of each cell's own $E$ and $\mathbf F$ (the intensity
$J + 3\,\hat n\cdot\mathbf H$ in every direction), whose error there is at most of the order of the
square of that 0.3 %. Outward rays start at the bottom of the swept shells with the diffusion
intensity $S + \mu\,(-dS/d\tau)$; inward rays start at the top with no incoming radiation (or
a bath or a mirror where the boundary asks for one). On a periodic wedge, a ray that leaves
through one side comes back through the other side in the matching direction of the set.
Each build sweeps every direction once: inward rays top-down, then outward rays bottom-up,
one shell at a time. The cut is one shell index for the whole mesh, found from whole radial
columns; with several MeshBlocks along x1 `RayCut` walks the columns level by level, and each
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
pattern. A run may rotate the set every `vet_gd_rotate_dt` of physical time
(`auto` = 20 times the first time step), and the closure is an exponential moving average over
the rotated sets (N = 128, on the live ray ring), so the pattern averages out instead of being frozen
into the solution. On the curved meshes a static envelope keeps its closure and its
equilibrium across a turn (section 2, well balance). The default is a fixed set
(`vet_gd_rotate_dt = 0`) on every mesh; the RSG and HG runs on the cubed sphere name a
rotation.

**Layout: cell moments, half-range face fluxes.** $E$ and the flux vector $\mathbf F$ live
at cell centres. Each face carries one energy flux, written in $E$; with the weight $w$ of
the kinetic share (a smooth function of the rays' non-locality $\langle|I - S|\rangle/J$) it is
a blend of

- $(1-w)$ times the telegraph flux: a compact diffusion / wave flux,
  $-(c/\chi_f)\,\partial_n(\mathsf D E)$ in the optically thick limit and the wave operator in
  the thin limit (no added dissipation needed), with the advective flux $\mathbf a E$ of
  radiation carried by the gas and the branch's flux of the last step as its memory
  (kept below $cE$ where $w = 1$ and the branch has no weight, not cut elsewhere, which would
  cost the second order);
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

In the four finished star runs no stage fell back and no step was redone or retried; the only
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
| angular momentum L_z | spherical polar and cubed sphere: exact with the L_z ledger (the thin share's and flux_cone's F_phi change are booked, not returned to the gas or the rings: USER 12-12); Cartesian: not a scheme property |
| linear momentum | the radial budget (spherical polar, cubed sphere) and Cartesian P (Cartesian meshes): every change is a face flux or a named physical source (gravity, the geometric pressure term, the radiation's boundary stress and hoop term, the reference force the hydro's well-balanced background gives) except the thin share of the cell flux (spherical polar, Cartesian), the primitive recovery's floors, the floor-gas cap and `merge_lat_mom = rigid`; booked per step by class with `hydro/p_ledger`; Cartesian P is not a discrete invariant on spherical-polar / cubed-sphere meshes |
| positivity | density by construction; E by the implicit operator and Zalesak limiters, with counted backstops; gas internal energy not by construction (the step is redone, or the radiation pays) |
| well-balance | equilibrium envelopes stay at rest to below 1e-8 of the sound speed |
| order | successive orders of the finest pair: 1.8 (time ladder of deck D), 1.9-2.3 (grid + time ladder of a linear wave); 2 also where the gas-radiation exchange is stiff (`order_stiff`) |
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
(pressure) flux, so no momentum or energy diffuses through a face that carries no mass. The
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
go back to neither the gas nor the rings (USER 12-12; `lz_return` removed): the $L_z$
ledger below books them. On the cubed sphere the gas phi momentum takes the faces'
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
printed); `layer_lz` (2:1 layers: the coarse face takes its sub-faces' torque, with the
radiation rows' own arms; `dLz_gr` <= 1e-13: the ledger would hide a loss there).

### Linear momentum: the radial budget on sp / cs, Cartesian P on a Cartesian mesh

The radiation momentum lives in the cells. Each cell's flux vector comes from its own row
with the momentum fluxes of its faces, one value per face, so the radiation stress is in flux
form, and the gas receives exactly the exchange term the row gives up. Gravity and the open
boundaries change the momentum as physical sources. One scheme term is not exact: on
spherical-polar and Cartesian meshes a thin cell's flux takes the share $w$ of the rays' own
flux (the thin share), whose radial momentum is printed on spherical polar, signed and absolute
(`HRFLUX thin share` lines, verbose >= 1).

`dfloor_flux_limit`'s held cells send the momentum they lose by a face floor flux to the
cells their outflow went to (a physical face's share is a boundary flux), as far as a
receiver at least as dense as the donor can take it without gaining more than 1e-2 of its
internal energy as kinetic energy (else that part is not moved, counted: fed into floor
gas, the held gas's momentum drove it and collapsed the bsg time step). What remains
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
balances gravity (`force_reference = wb_level` or `wb_arad`, held by the well-balanced hydro). The steady start
(`steady_init = steady`) begins from the scheme's own discrete equilibrium. The remaining
motion is at the solver-tolerance level, not round-off.

The well-balanced reference of a fresh star start is `force_reference = wb_level` (the reference on Phi_eff level sets, rebuilt from the force the solve gave the gas); the time-fixed `wb_arad` stays available by name. A time-evolving
reference (a total-pressure walk) exists as an opt-in for relaxed restarts, outside this
release. It is not used by default because on fresh and convective decks it does not improve
the balance, and its automatic join radius is misplaced on t9mlt. (Jing-Ze Ma, Claude Opus 5.5)

A rotating ray set is a new angular discretisation at every turn, so its closure of the same
static state differs by the set's pattern error (~1e-4 in F) and a static envelope has no
discrete equilibrium to keep (v/c_s ~1e-4 - 1e-3). On the curved meshes the
EMA ring takes up the pattern change of a turn in its offsets (the boundary's same-state
Delta, weight a = a_ch alone, a_ch the change test of one set at two times): a set change
then moves the closure only where the state moved, so a static state keeps its closure, its
force and its equilibrium for any turn and cross-fade weight. On the cubed sphere the ring
also carries the cells' face half ranges.

Test: `wb_sp`, `wb_cs` (max |v|/c_s <= 1e-8 over the run; measured 6e-9 and 5e-10; with
the rotating sets `_rot` 6e-9 and 7e-9).
`wb_cs` withholds the static radiation force and cannot see a spurious one on the cubed
sphere; `shell_force_cs` (the lateral flux balance) does.

### Order of accuracy in space and time

The face terms are second order in space by design. What the tests measure:

- Time, deck D (spherical shell, kinematic gas, dt halved from 1/16 to 1/256 on a fixed
  grid): the successive orders are 1.57, 1.61, 1.84 (E), 1.50, 1.52, 1.81 (F_r) and 1.34,
  1.43, 1.83 (T), below 2 on the whole ladder. The finest pair differs by 3.15e-5 (E),
  1.68e-4 (F_r) and 6.9e-6 (T). The loss is attributed to the weight 1/(1 + z), z = c dt/dx,
  of the stage-2 closure line (not measured on this release).
- Grid and time step together, a linear radiation-hydro wave (N = 16 ... 128): the orders are
  2.12, 2.26 (E) and 1.48, 1.95 (v); the finest pair differs by 4.36e-3 (E) and 9.81e-3 (v).

The exchange is not stiff in either deck. Where it is stiff, the production tableau
(SDIRK2) is second order with the slope-limited exchange (once the key time2_gtime_slope, now fixed; the default on a fresh
run; `order_stiff`, a trapped radiation-acoustic wave) and first order without it: on a
radiation-acoustic wave (64 cells, dt halved) the successive orders of E without it are 1.08,
1.04 at x = 100 and fall 1.51, 1.34, 1.20 at x = 1 and at x = 10 (an earlier
ESDIRK tableau: 2.0 in all three; from a study on the release aa2646b92, not a suite test).

**The reference-force work (`force_reference = wb_level` or `wb_arad`, `force_reference_work = split`) is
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

Test: `order_time` (order of the finest pair >= 1.7), `order_space` (linear
radiation-hydro wave on a Cartesian mesh, finest pair >= 1.7), `order_mhd` (radiation-modified fast wave under `<mhd>`, non-stiff and stiff exchange and with Ohmic and ambipolar diffusion, time step halved, finest pair >= 1.7), `order_stiff` (trapped
radiation-acoustic wave, time step halved, finest pair >= 1.7).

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
the cylinder E and the energy flux Phi are within 1.1 % and 1.2 % of exact transport; the face
momentum F there is about 20 % above it (likely the
harmonic face opacity at the sharp edge; not measured).

Test: `idort_beams` (L1 of E and the beam energy within 5 % of 0.1772 and 1.193), `idort_shadow`, `idort_shadow_gl` (L1
0.014 and 0.013), `idort_cylinder` (E and Phi outside 0.011 and 0.012), `nlte_eps1e-1`, `nlte_eps1e-4` (J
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
lateral faces of spherical polar and the cubed sphere is also interpolated by optical depth,
as at every Cartesian face. On the cubed sphere the cell centres are skewed about a lateral
face: only the normal pressure's drop, the one in the face's energy flux, goes by depth, the
rest of the stress is the plain mean; at a panel seam the stress is moved along the seam from
the middle of the two centres to the face's centre. Known limit: where layers 3 or 10 times
as dense cross a seam, the force on the dense cells next to it is still off by up to 6 to 10 %
(`split`: 43 to 54 %) and on light ones by up to 34 %, no less on a finer mesh (16 and 32 cells
a panel edge). Weighing the shift by the cells' optical depths along the seam does not help.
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
exactly. The restart file also records every key, and a restart uses the recorded value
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
and an unsupported combination of keys (mesh refinement, $\hat c<c$, removed keys or values,
missing prerequisites) stops the run with a FATAL error naming the key. Some counted
corrections (paid floor raises, limiter remnants, the automatic backward-Euler back-off
after a stage fallback) are reported only in the end-of-run summary; the floor-gas cap prints every
`floorcap_report` cycles. See [OUTPUTS.md](OUTPUTS.md).

### Cartesian, spherical-polar and cubed-sphere meshes, one implementation

The face and cell kernels are written once in terms of cell volumes, face areas,
centre-to-centre distances and each cell's local orthonormal frame, which each mesh supplies
(the exact AthenaK volumes and areas on curved meshes). Supported: Cartesian 2-D and 3-D,
spherical polar 2-D (axisymmetric) and 3-D (wedges, full sphere (not tested, below); radial
stretching allowed) and the cubed sphere. The mesh must not be refined (FATAL).

One sc method: the rays are one shell sweep on every mesh (`rays/sc_sph_sweep.cpp`). On a
Cartesian mesh x1 plays r: the shells are the x1 layers, each direction's foot is a constant
offset, the wall maps are identities, and the face sums are made in the
sweep (the x1 face crossing of each segment, the foot shift across the lateral faces); the
cubed sphere has its own shell kernel on the same core (`rays/sc_cs_sweep.cpp`). The
Cartesian sweep that preceded it, and its moment averaging of rotating sets (now the ring,
as on the curved meshes), were retired (Jing-Ze Ma (with Claude Opus 5.5)). Geometry-specific
by construction: the return of the thin share's L_z per azimuthal ring (spherical polar) or
per x1 shell (cubed sphere).

Tests: the `*_sp` and `*_cs` variants above; `order_space` on a Cartesian mesh.

### In the code but not tested

No deck in `tests/vet_clean` or `inputs/stars` and no test of the suite covers the
following. The properties of this section are not verified there.

| feature | state | what is tested instead |
|---|---|---|
| spherical polar with the poles (full sphere, `<mesh>/use_polar_boundary`) under the rays | accepted, not tested | wedges clear of the poles; the full sphere on the cubed sphere (`*_cs`) |
| stretched theta (`<mesh>/use_grid_stretch_theta`, `theta_plateau`) under the rays | accepted, not tested | uniform theta; radial stretching in the star decks |
| several MeshBlocks along x1 under the rays | spherical-polar wedges: the levels are swept in turn from the boundary shell handed on (`ScX1Hand`); the first build's intensities and closure are bitwise those of one MeshBlock along x1 (1, 2, 4 levels, 1, 2, 4 ranks), also with the ray cut (`ScCutSet`: each level from its own cut); tile mode needs tiles of the MeshBlock's lateral size; the solve (multigrid tiles, line solves, Krylov partials per MeshBlock) differs at its tolerance. The full sphere sweeps the same way (the band through both poles). On wedges the exact halo lists, the raw global band and the band ring serve every level (bitwise to the ring off, 1, 2, 4, 8 ranks). The cubed sphere: the same level sweep on the dense band (no compact lists, no band ring) | `x1_blocks_sp` (ranks and restart bitwise, the difference to one MeshBlock reported); `x1_blocks_cs` (1 and 2 MeshBlocks along x1 with `layout_tile_x1`, 1, 2, 4 ranks and restart: bitwise) |
| several MeshBlocks along x1 on a Cartesian mesh (the slab) | the levels swept in turn as on wedges (`ScX1Hand`), the face sums of the boundary shells handed on (`ScSlabFaceX1`); x1 periodic: every pass from the periodic image handed over the wrap links (the other end's exit shells to the end levels' x1 ghosts); the geometry and the shadow gas by the cell's mesh index; bitwise to one MeshBlock with `layout_tile_x1` (Jing-Ze Ma (with Claude Opus 5.5)) | `x1_blocks_cart` (open shadow and periodic radwave: 1 / 2 / 4 MeshBlocks and 2 ranks bitwise) |
| layered mesh (`<mesh>/layer_f`, `layer_f1`, `layer_rows`; KEYS.md) with `<rad_vet>` | x1 layers of their own lateral (and x1) resolution, 2:1 at each interface; the rays sweep the layers as levels along x1, an x1 ghost across an interface is the other layer's cell with its true geometry; the interface fluxes are the sums of the fine faces (mass, energy, radial momentum exact) | `layer_rays` (a Cartesian slab with lateral layers 1:2:1 on 4 ranks: restart bitwise, no `CLEAN WARNING`) |
| `star_vet` (and its drive) with several MeshBlocks along x1 | spherical-polar wedges: the problem generator works on the global radial column (`x1rows::Column`, index i + nx1 lx1): the IC grid and its fine-grid margins, the balanced IC march, the thin-atmosphere module force, the frozen and adaptive MLT faces, the equilibrium start, the drive's shells, potential and face sums (exact, `repro::HistSums`); the history picks its faces by global x1 index (each face once); the radial faces and centres come from the global x1 index under `<mesh>/layout_invariant` (spherical polar and cubed sphere); with `layout_tile_x1` bitwise to one MeshBlock along x1 (1, 2, 4 MeshBlocks, 1, 2, 4 ranks, restarts at cycle 0 and later: the tiny BSG, `star_small` and the RSG deck on a wedge); the cubed sphere keeps one MeshBlock along x1 (rad_vet), the drive and `mlt_closure = adaptive` need `layout_invariant`, `star_strip_bg` one MeshBlock along x1 (FATAL otherwise) (Jing-Ze Ma (with Claude Opus 5.5)) | `x1_blocks_star` (2 MeshBlocks along x1 vs 1, 2 ranks, restart; the drive's ledger on) |
| radiation with MHD (`<mhd>` in place of `<hydro>`; `RadiationVet::EmagBuild` takes \|B\|^2/2 out of the gas energy) | accepted with the SDIRK2 stages of the stars (the stage-1 solve takes the field B^n + g (B* - B^n) through \|B\|^2/2, B* and the flux state's EMFs take the stage-2 CT update with the Heun weights; second order also where the exchange is stiff and with Ohmic and ambipolar diffusion explicit in the stages, `order_mhd`), tested on small boxes and shells of the three geometries with Ohmic and ambipolar diffusion, ideal and general EOS (`mhd_vet`, `mhd_geneos`, `mhd_equil`), linear waves (`mhd_radwave_sc`) and well-balanced envelopes (`mhd_wb`: a field's own J x B truncation is not withheld), a star only as a short test (star_vet on spherical polar with a weak seed field, smallest beta 1e5; `dfloor_flux_limit`, `floorcap_rho`, `dt_floor_courant` and the signal-speed taper as under `<hydro>`, `merge_lat_rc` FATAL), not with super-time-stepping; `<hydro>` and `<mhd>` together are FATAL | hydrodynamics only |

## 3. Code map

![One time step](figures/flow/step.svg)

[WORKFLOW.md](WORKFLOW.md): flow charts of a step, a stage, the closure and the linear solve, and the list of files.
Start in `src/rad_vet/rad_vet_tasks.cpp`.  Outside `src/rad_vet`: `driver/driver.cpp` (the step), `driver/dt_retry.cpp`
(checkpoint), `utils/imex_sdirk2.hpp` (tableaux), `utils/repro_sum.hpp` (layout-invariant sums),
`utils/x1_rows.hpp` (MeshBlock rows along x1), `bvals/physics/rad_vet_bcs.cpp`.

## 4. How to cite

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
