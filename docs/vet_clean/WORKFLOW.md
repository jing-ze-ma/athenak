# Code layout

How the radiation module `src/rad_vet/` is laid out: what runs, in what order, and which file holds
it. To read the code, open `rad_vet_tasks.cpp` first. It holds the task list and the radiation solve
as a list of named steps. Every source file starts with what it does, from where it is called and
where it calls into. The method is described in [SCHEME.md](SCHEME.md), the input keys in
[KEYS.md](KEYS.md).

In the charts a box names the step, the function and the file. Yellow boxes are decisions.

## 1. One time step

![One time step](figures/flow/step.svg)

| step | detail | keys |
|---|---|---|
| checkpoint | Only with `dt_retry`. It keeps every state array of the hydrodynamics and the radiation (not scratch that each call remakes, such as the ray tables' work array). | `time/dt_retry` |
| valid slope | `Time2Active`: the two-stage scheme is on and the slope of the last step's solve is known. The first step has none. | `time_scheme` |
| radiation stage | `Time2Stage`: `Time2FormStage` forms the starting point of the stage (slopes, and the limited face energy fluxes of `Time2FaceFct`), then `RunStage` runs the solve of section 2. |  |
| failed stage | The solve did not converge, the energy density is negative, or the gas energy is below its floor (`VerdictState`). `Time2Restore` puts the start of the step back, and the hydrodynamics and one backward-Euler solve redo it. If a retry was asked for already, the redo is skipped. |  |
| backward Euler | One implicit solve over the whole step (`BackwardEuler`); it also gives the slope for the next step. | `time_scheme` |
| retry | A solve that fails after that asks for a smaller step (`DtRetry::Failed`, `DtRetry::Retry`). | `time/dt_retry` |
| accepted step | The swept intensities become the stored ones (`HrTdAccept`, section 3) only now, so a retried attempt leaves them as they were. |  |

## 2. One radiation solve

![One radiation solve](figures/flow/solve.svg)

The steps from the closure to the ray moments are the function `StageSolve` in `rad_vet_tasks.cpp`. The
other boxes are tasks of the same list (`AssembleRadVetTasks`). The passes are drawn in more detail
below.

![The passes of one solve](figures/flow/passes.svg)

| step | detail | keys |
|---|---|---|
| old E and gas | The start of the stage, with the increments of the IMEX stages (`OldVector`). |  |
| right-hand side and operator | `RightHandSide` in `rad_vet_rhs.cpp`, `PreconditionerSetup` in `rad_vet_solver.cpp`. | `advect_face`, `advect_cross_face`, `coupling`, `gas_feedback` |
| solve for E | BiCGStab (`SolveBiCGStab`) with the operator `ApplyOperator` and the multigrid cycle `VCycle`, all in `rad_vet_solver.cpp`. | `solver_tol`, `solver_maxit`, `solver_mg_levels` |
| cell fluxes F | No face-flux solve. The face energy flux is a blend of the telegraph flux and the rays' half ranges, written in E (`FaceWeights`, `HrBranch`, `HrDiffusion` in `solve/rad_vet_faces.hpp`). `HrCellFlux` (`solve/rad_vet_flux.cpp`) gives each cell its flux vector F from the cell's backward-Euler row, with the faces' momentum fluxes `HrPi` (spherical polar: the levers and curvature terms `HrLever`, `HrCurv`; all in `solve/rad_vet_flux.hpp`), so momentum is exact; `HrRingSums` measures the L_z of each x1 ring. In the passes `VelocityUpdate` calls it for the gas momentum of the iterate. `CsFaceTie` (`solve/rad_vet_seam.cpp`) gives a face shared by two MeshBlocks one value. |  |
| changes settled | Changes of E and of the gas velocity below the tolerance, or at their round-off level (`PassSettled`). | `newton_tol`, `newton_conv_max`, `newton_maxit`, `newton_dv_tol`, `newton_first_norm` |
| write-back | E, the cell fluxes, the face fluxes, the gas and the slopes. `HrFaceF` sets each face's F to the energy flux that moved E. The limiter `WbFct` (`limits/rad_vet_fct.cpp`) limits the face energy fluxes so that E stays above its floor. `HrBooks` prints the solve's energy and momentum books; the books of angular momentum and boundary energy are in `io/rad_vet_ledger.cpp`. |  |
| floors accepted or not | `VerdictState`: a stage fails, or the step asks for a retry. | `floorcap_rho`, `floorcap_v`, `floorcap_lz` |
| after the solve | `GasUpdate`: caps on floor gas, ghost zones of the gas, primitives. |  |

## 3. The closure and the rays

![The closure and the rays](figures/flow/closure.svg)

The chart is for the SDIRK2 stages (`<hydro>` and `<mhd>`). The rays are time dependent: the
intensity of every direction is kept for the last two steps (I^n and I^n-1), and a sweep takes the
rays' own time derivative from them. The first build of a fresh run is
a static sweep of the start state, which gives I^0 (`HrTdInit`, `HrTdKeep`); a restart reads
both from the restart file. A step sweeps the rays once. The method: [SCHEME.md](SCHEME.md),
section 5.

| when | sweeps |
|---|---|
| two-stage step | One. Stage 1 takes a line in time through the moments of the last two steps (`ClosureExtrap`), no sweep. Stage 2 sweeps in its second pass (`ClosureIterate`), at its first iterate: the rays' BDF2 step from I^n and I^n-1 (`HrTdBdfVec`). Its intensities are I^n+1 once the step is accepted, its moments the newest point of the next line. |
| two-stage step without that history | Two, one in each stage: the second step of a fresh run, the steps after a backward-Euler step, the step in which a rotating set turns and the next one (`HrTdLateReady`). `HrTdStage1Vec` keeps the stage vector between them. Also every step with `closure_builds = 2`. |
| backward-Euler step | One, once the step is accepted (`HrTdAccept`): the rays' backward-Euler step from I^n, whose moments are kept for the next closure (`ClosureAfterSolve`). The solve itself takes the stored moments. |
| first step | Two: the static sweep of the start state before its solve (`BuildClosure`, `PredictState`) and the accepted sweep. With `dt_retry` a fresh start redoes its first step with the closure of its end state while those moments still change (`ClosureRedo`, at most 20 times). |
| steady start | Two per pass, before and after its solve (`SteadyStart` in `rad_vet_steady.cpp`); its sweeps are static. |

The direction sets are in `closure/rays/sc_directions.cpp`, the halo exchange of a sweep in `closure/rays/sc_sph_halo.cpp` and
`closure/rays/sc_cs_halo.cpp`. The ray cut (`RayCut`) walks each column level by level along x1; every
level then starts its sweep at its own cut shell (`ScCutSet`), and levels wholly below the cut are not swept.

## 4. Files

Paths are relative to `src/rad_vet/`.

| file | what |
|---|---|
| `rad_vet_tasks.cpp` | Task list, the radiation solve as named steps |
| `rad_vet.cpp`, `rad_vet.hpp` | Constructor; the class |
| `rad_vet_newdt.cpp` | Time step, signal speed for the hydrodynamics |
| `solve/rad_vet_update.cpp` | Write-back of a solve (`WriteBack`), its verdict (`VerdictState`) |
| `solve/rad_vet_imex.cpp` | Stages of a step, backward-Euler step, restore after a failed stage |
| `solve/rad_vet_rhs.cpp`, `solve/rad_vet_newton.cpp`, `solve/rad_vet_solver.cpp` | Start of a stage, right-hand side; the passes in call order (first iterate, closure and opacity, rows, gas temperature, momentum and the face drag, stop test); face coefficients and the face gate (`FaceBracket`), operator, preconditioner, BiCGStab |
| `solve/rad_vet_flux.cpp`, `solve/rad_vet_flux.hpp` | Cell fluxes from the half-range face fluxes (`HrCellFlux`), the face energy flux at the write-back (`HrFaceF`), the energy and momentum books (`HrBooks`); the faces' momentum flux, lever and curvature term (device) |
| `solve/rad_vet_seam.cpp`, `solve/rad_vet_steady.cpp` | Shared faces, the cubed sphere's lateral stress; steady start |
| `solve/rad_vet_args.hpp`, `solve/rad_vet_faces.hpp`, `solve/rad_vet_rows.hpp` | Device functions |
| `limits/rad_vet_fct.cpp` | Limited face energy fluxes |
| `matter/rad_vet_opacity.cpp`, `matter/rad_vet_opacity.hpp` | Opacity of the gas; the opacity laws (device) |
| `matter/rad_vet_gas.cpp`, `matter/rad_vet_momentum.hpp` | Gas after the solve; momentum device functions |
| `matter/rad_vet_advect.cpp` | The face velocity that carries E (`FaceSlip`, from the hydro's mass fluxes) and the implicit pdV work (`PdvFaces`, `PdvHydro`, `PdvStage`) |
| `matter/rad_vet_reference.cpp` | The well-balanced force reference (`force_reference`) and the split reference work |
| `matter/rad_vet_fluid.hpp`, `matter/rad_vet_signal.hpp` | `FluidRef`: one accessor for `<hydro>` or `<mhd>`; the radiation signal speed for the hydrodynamics' time step |
| `closure/rad_vet_closure.cpp`, `closure/rad_vet_closure.hpp` | Closure of a stage, predicted state, call of the rays, the first-step closure redo; Levermore's factor, boundary ghosts (device) |
| `closure/rad_vet_closure_td.cpp` | The time-dependent ray state I^n, I^n-1 (`HrTdInit`, `HrTdBdfVec`, `HrTdAccept`, `HrTdStage1Vec`, the stored shells `HrTdBase`, restart channels `HrTdRst`) |
| `closure/rad_vet_closure_rays.cpp`, `closure/rad_vet_closure_faces.cpp` | Closure of a cell, the ray cut (`RayCut`); ray sums on faces |
| `closure/rad_vet_moments.hpp` | Moment device functions |
| `grid/rad_vet_init.cpp`, `grid/rad_vet_geometry.cpp`, `grid/rad_vet_bvals.cpp`, `grid/rad_vet_reduce.hpp` | Arrays; geometry; ghost zones; global sums |
| `io/rad_vet_ledger.cpp`, `io/rad_vet_restart.cpp` | Books of angular momentum and boundary energy, reports; restart records |
| `io/rad_vet_dtretry_visit.hpp` | Members of the dt-retry checkpoint, generated by `tools/dtretry_gen.py` ([BUILD.md](BUILD.md)) |
| `params/rad_vet_params.cpp`, `params/rad_vet_params_matter.cpp`, `params/rad_vet_params_closure.cpp`, `params/rad_vet_params_implicit.cpp`, `params/rad_vet_defs.hpp` | Keys; array slots and small structs |
| `closure/rays/sc_cart_setup.cpp`, `closure/rays/sc_cart_sum.hpp` | Short characteristics on a Cartesian mesh: the angle sets, beams, the slab of the shell sweep (x1 plays r), its x1-periodic passes and face sums |
| `closure/rays/sc_sph_sweep.cpp`, `closure/rays/sc_sph_sweep_slab.cpp`, `closure/rays/sc_sph_sweep_shell.inc`, `closure/rays/sc_sph_sweep_body.inc`, `closure/rays/sc_sph_walls.cpp` | Short characteristics: the shell sweep of spherical polar and (its own file) of the Cartesian slab; walls, the levels along x1 and each level's cut (`ScCutSet`) |
| `closure/rays/sc_sph_halo.cpp`, `closure/rays/sc_sph_halo_exact.cpp` | Spherical-polar halos: the sweep's exchange; exact lists of the ghosts it reads |
| `closure/rays/sc_overlap.cpp`, `closure/rays/sc_overlap.hpp`, `closure/rays/sc_overlap_sweep.cpp`, `closure/rays/sc_overlap_layer.cpp`, `closure/rays/sc_cs_overlap.cpp`, `closure/rays/sc_ov_build.cpp`, `closure/rays/sc_ov_build.hpp` | The ray foot as the exact overlap of two shells' cells, its tables (spherical polar, the layers' 2:1 interfaces, the cubed sphere), the sweep kernel of the plain shells, the rows made on the device |
| `closure/rays/sc_sph_globalband.cpp`, `closure/rays/sc_band.hpp` | Stretched theta and the full sphere, all bands in one exchange; band cell positions and spacings |
| `closure/rays/sc_cs_sweep.cpp`, `closure/rays/sc_cs_shell.inc`, `closure/rays/sc_cs_halo.cpp`, `closure/rays/sc_cs_setup.cpp`, `closure/rays/sc_cs.hpp`, `closure/rays/sc_cs_unfold.hpp` | Short characteristics, cubed sphere; its lateral stencil; a panel's unfolded lattice and the foot of an upwind point |
| `closure/rays/sc_source.cpp`, `closure/rays/sc_build.cpp`, `closure/rays/sc_setup.cpp`, `closure/rays/sc_tables.cpp`, `closure/rays/sc_directions.cpp`, `closure/rays/sc_bandring.cpp` | Shared by both curved meshes |
| `closure/rays/sc_ray.hpp`, `closure/rays/sc_segment.hpp`, `closure/rays/sc_halo.hpp`, `closure/rays/sc_foot.hpp` | Upwind core of a ray shared by the sp and cs sweeps; segment kernels and launch policies; halo helpers; the Cartesian slab's conservative PLM foot |

Outside the module: `driver/driver.cpp` (the step), `driver/dt_retry.cpp` (checkpoint), `utils/imex_sdirk2.hpp`
(tableaux), `utils/repro_sum.hpp` (layout-invariant sums), `utils/x1_rows.hpp` (the MeshBlock rows
along x1, for a problem generator that walks a column from x1min), `utils/host_pump.hpp` (copies to
the host behind the kernels), `reconstruct/wb_wall.hpp` (the wall cell's slope),
`hydro/hydro_mergelat.cpp` (merged lateral cells), `bvals/physics/rad_vet_bcs.cpp` (boundary
conditions), `mesh/mesh_layers.cpp` (layered meshes: the `layer_*` keys and the
exchanges across the layer interfaces).

The charts are drawn from the Mermaid sources in `docs/vet_clean/figures/flow/` by `flow.py --render`. `flow.py
--check` fails when a function, file or key named in a chart or on this page does not exist.
