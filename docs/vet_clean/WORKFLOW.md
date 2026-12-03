# Code layout

How the radiation module `src/rad_vet/` is laid out: what runs, in what order, and which file holds
it. To read the code, open `rad_vet_tasks.cpp` first. It holds the task list and the radiation solve
as a list of named steps. Every source file starts with what it does, from where it is called and
where it calls into. The method is described in [SCHEME.md](SCHEME.md), the input keys in
[KEYS.md](KEYS.md).

In the charts a box names the step, the function and the file. Yellow boxes are decisions.

## 1. One time step

![One time step](figures/flow/step.svg)

| step | detail |
|---|---|
| checkpoint | Only with `dt_retry`. It keeps every state array of the hydrodynamics and the radiation (not scratch that each call remakes, such as the ray tables' work array). |
| valid slope | `Time2Active`: the two-stage scheme is on and the slope of the last step's solve is known. The first step has none. |
| radiation stage | `Time2Stage`: `Time2FormStage` forms the starting point of the stage (slopes, and with `time2_face_fct` the limited face energy fluxes of `Time2FaceFct`), then `RunStage` runs the solve of section 2. |
| failed stage | The solve did not converge, the energy density is negative, or the gas energy is below its floor (`VerdictState`). `Time2Restore` puts the start of the step back, and the hydrodynamics and one backward-Euler solve redo it. If a retry was asked for already, the redo is skipped. |
| backward Euler | One implicit solve over the whole step (`BackwardEuler`); it also gives the slope for the next step. |
| retry | A solve that fails after that asks for a smaller step (`DtRetry::Failed`, `DtRetry::Retry`). |

## 2. One radiation solve

![One radiation solve](figures/flow/solve.svg)

The steps from the closure to the ray moments are the function `StageSolve` in `rad_vet_tasks.cpp`. The
other boxes are tasks of the same list (`AssembleRadVetTasks`).

| step | detail |
|---|---|
| old E and gas | The start of the stage, with the increments of the IMEX stages (`OldVector`). |
| right-hand side and operator | `RightHandSide` in `rad_vet_rhs.cpp`, `PreconditionerSetup` in `rad_vet_solver.cpp`. |
| solve for E | BiCGStab (`SolveBiCGStab`) with the operator `ApplyOperator` and the multigrid cycle `VCycle`, all in `rad_vet_solver.cpp`. |
| face fluxes F | `FluxSolve`: one line system per x1 line. `FluxSchur` (`rad_vet_flux_schur.cpp`) makes the lines exact across blocks, `FluxCone` (`rad_vet_flux_bounds.cpp`) bounds F by c E, `FluxTie` and `FluxCsShared` (`rad_vet_flux_seam.cpp`) give a shared face one value. |
| changes settled | Changes of E and of the gas velocity below the tolerance, or at their round-off level (`PassSettled`). |
| write-back | E, the cell and face fluxes, the gas and the slopes. With `clean_wb_fct` the limiter `WbFct` (`rad_vet_fct.cpp`) limits the face energy fluxes so that E stays above its floor. The books of angular momentum and boundary energy are in `rad_vet_ledger.cpp`. |
| floors accepted or not | `VerdictState`: a stage fails, or the step asks for a retry. |
| after the solve | `GasUpdate`: caps on floor gas, ghost zones of the gas, primitives. |

## 3. The closure and the rays

![The closure and the rays](figures/flow/closure.svg)

The chart is for the default `closure_form` = extrap1 with the SDIRK2 stages (`<hydro>` and `<mhd>`). A step then sweeps the
rays once.

| when | sweeps |
|---|---|
| two-stage step | One, in the second pass of stage 1 (`ClosureIterate`). Stage 2 takes a line in time through the stage-1 moments of this step and the last one. |
| backward-Euler step | One, after the solve (`RayMoments`). After a failed stage its sweep comes on top. |
| first step | Two: before and after its solve. No moments are stored yet, so `BuildClosure` predicts the state first. |
| steady start | Two per pass, before and after its solve (`SteadyStart` in `rad_vet_steady.cpp`). |

With rotating direction sets (`ring`), `RingMoments` in `rad_vet_closure_ring.cpp` sweeps the two
live sets and mixes their moments with those of the older sets. The direction sets and their rotation are
in `closure/rays/sc_directions.cpp`, the halo exchange of a sweep in `closure/rays/sc_sph_halo.cpp` and
`closure/rays/sc_cs_halo.cpp`. The ray cut (`RayCut`) walks each column level by level along x1; every
level then starts its sweep at its own cut shell (`ScCutSet`), and levels wholly below the cut are not swept.

## 4. Files

Paths are relative to `src/rad_vet/`.

| file | what |
|---|---|
| `rad_vet_tasks.cpp` | Task list, the radiation solve as named steps |
| `rad_vet.cpp`, `rad_vet.hpp` | Constructor; the class |
| `rad_vet_flux.cpp`, `rad_vet_update.cpp`, `rad_vet_newdt.cpp` | Face fluxes; write-back; time step, signal speed for the hydrodynamics |
| `solve/rad_vet_imex.cpp` | Stages of a step, backward-Euler step, restore after a failed stage |
| `solve/rad_vet_rhs.cpp`, `solve/rad_vet_newton.cpp`, `solve/rad_vet_solver.cpp` | Start of a stage, right-hand side; the passes (first iterate, gas temperature, momentum, stop test); operator, preconditioner, BiCGStab |
| `solve/rad_vet_flux_schur.cpp`, `solve/rad_vet_flux_seam.cpp`, `solve/rad_vet_steady.cpp` | Face-flux lines across blocks; shared faces; steady start |
| `solve/rad_vet_args.hpp`, `solve/rad_vet_faces.hpp`, `solve/rad_vet_rows.hpp`, `solve/rad_vet_flux.hpp` | Device functions |
| `limits/rad_vet_fct.cpp`, `limits/rad_vet_flux_bounds.cpp` | Limited face energy fluxes; F bounded by c E |
| `matter/rad_vet_opacity.cpp`, `matter/rad_vet_opacity.hpp` | Opacity of the gas; the opacity laws (device) |
| `matter/rad_vet_gas.cpp`, `matter/rad_vet_momentum.hpp` | Gas after the solve; momentum device functions |
| `matter/rad_vet_fluid.hpp` | `FluidRef`: one accessor for `<hydro>` or `<mhd>` |
| `closure/rad_vet_closure.cpp`, `closure/rad_vet_closure.hpp` | Which closure, predicted state, call of the rays; Levermore's factor, boundary ghosts (device) |
| `closure/rad_vet_closure_rays.cpp`, `closure/rad_vet_closure_faces.cpp` | Closure of a cell, the ray cut (`RayCut`); ray sums on faces |
| `closure/rad_vet_closure_ring.cpp`, `closure/rad_vet_moments.hpp` | Rotating direction sets; moment device functions |
| `grid/rad_vet_init.cpp`, `grid/rad_vet_geometry.cpp`, `grid/rad_vet_bvals.cpp`, `grid/rad_vet_reduce.hpp` | Arrays; geometry; ghost zones; global sums |
| `io/rad_vet_ledger.cpp`, `io/rad_vet_restart.cpp` | Books of angular momentum and boundary energy, reports; restart records |
| `io/rad_vet_dtretry_visit.hpp` | Members of the dt-retry checkpoint, generated by `tools/dtretry_gen.py` ([BUILD.md](BUILD.md)) |
| `params/rad_vet_params.cpp`, `params/rad_vet_params_matter.cpp`, `params/rad_vet_params_closure.cpp`, `params/rad_vet_params_implicit.cpp`, `params/rad_vet_defs.hpp` | Keys; array slots and small structs |
| `closure/rays/sc_cart_setup.cpp`, `closure/rays/sc_cart_sum.hpp` | Short characteristics on a Cartesian mesh: the angle sets, beams, the slab of the shell sweep (x1 plays r), its x1-periodic passes and face sums |
| `closure/rays/sc_sph_sweep.cpp`, `closure/rays/sc_sph_sweep_shell.inc`, `closure/rays/sc_sph_sweep_body.inc`, `closure/rays/sc_sph_walls.cpp` | Short characteristics: the shell sweep of spherical polar and of the Cartesian slab; walls, the levels along x1 and each level's cut (`ScCutSet`) |
| `closure/rays/sc_sph_halo.cpp`, `closure/rays/sc_sph_halo_exact.cpp`, `closure/rays/sc_sph_halo_fused.cpp` | Spherical-polar halos: the sweep's exchange; exact lists of the ghosts it reads; the merged halo of two sets swept together |
| `closure/rays/sc_sph_facesum.cpp`, `closure/rays/sc_sph_facesum.hpp` | Spherical polar: the r-face sums of `closure_consistency` made in the sweep |
| `closure/rays/sc_sph_globalband.cpp`, `closure/rays/sc_band.hpp` | Stretched theta and the full sphere, all bands in one exchange; band cell positions and spacings |
| `closure/rays/sc_cs_sweep.cpp`, `closure/rays/sc_cs_shell.inc`, `closure/rays/sc_cs_halo.cpp`, `closure/rays/sc_cs_setup.cpp`, `closure/rays/sc_cs.hpp` | Short characteristics, cubed sphere; its lateral stencil |
| `closure/rays/sc_source.cpp`, `closure/rays/sc_build.cpp`, `closure/rays/sc_setup.cpp`, `closure/rays/sc_tables.cpp`, `closure/rays/sc_directions.cpp`, `closure/rays/sc_bandring.cpp` | Shared by both curved meshes |
| `closure/rays/sc_ray.hpp`, `closure/rays/sc_segment.hpp`, `closure/rays/sc_halo.hpp` | Upwind core of a ray shared by the sp and cs sweeps; segment kernels and launch policies; halo helpers |

Outside the module: `driver/driver.cpp` (the step), `driver/dt_retry.cpp` (checkpoint), `utils/imex_sdirk2.hpp`
(tableaux), `utils/repro_sum.hpp` (layout-invariant sums), `utils/x1_rows.hpp` (the MeshBlock rows along x1, for a problem generator that walks a column from x1min), `bvals/physics/rad_vet_bcs.cpp` (boundary conditions), `mesh/mesh_layers.cpp` (layered meshes: the `layer_*` keys and the
exchanges across the layer interfaces).

The charts are drawn from the Mermaid sources in `docs/vet_clean/figures/flow/` by `flow.py --render`. `flow.py
--check` fails when a function, file or key named in a chart or on this page does not exist.
