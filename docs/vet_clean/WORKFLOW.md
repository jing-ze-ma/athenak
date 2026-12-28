# Code layout

What runs in the radiation module `src/rad_vet/`, in what order, and which file holds it. The method
is described in [SCHEME.md](SCHEME.md), the lines of light in [LC.md](LC.md), the input keys in
[KEYS.md](KEYS.md).

There are four charts, from the outside in: a time step, one radiation solve in it, the closure that
the solve needs, and the lines of light that the closure is made from. Read a chart from top to
bottom. Each box says what is done, then the function and its file. A yellow box is a question, a
green one is where the shape of the mesh enters. The last chart shows the files and who calls whom.

To read the code, open `rad_vet_tasks.cpp` first: it holds the list of tasks and the solve as a list
of named steps. Every source file starts with what it does, who calls it and what it calls.

## 1. One time step

![One time step](figures/flow/step.svg)

The gas moves explicitly and the radiation implicitly, in two stages. Each stage solves for the
radiation over the part g = 0.29 of the step. If a stage fails, the whole step is done again with one
simpler solve (backward Euler).

| step | detail | keys |
|---|---|---|
| checkpoint | Keeps every array of the gas and the radiation that a second try needs. | `time/dt_retry` |
| valid slope | The two stages need the slope that the last step's solve left. The first step has none. | `time_scheme` |
| radiation stage | `Time2FormStage` makes the starting point of the stage, with limited face energy fluxes (`Time2FaceFct`); `RunStage` runs the solve of section 2. | |
| failed stage | The solve did not converge, or an energy came out below its floor. | `floorcap_rho`, `floorcap_v` |
| retry | A step that fails after that too is done again with a smaller dt. | `time/dt_retry` |
| accepted | Only now does the light of this step become the old light of the next one, so a step that is thrown away leaves no trace. | |

## 2. One radiation solve

![One radiation solve](figures/flow/solve.svg)

The unknown is the radiation energy density E of each cell. The passes in the middle repeat because
the gas temperature, the opacity and the gas velocity change with E.

| step | detail | keys |
|---|---|---|
| closure | Section 3. | |
| face coefficients | A face's energy flux is written with the E of its two cells. It blends the diffusion flux with the light that the lines carry through the face (`FaceWeights`, `HrDiffusion`). | |
| right-hand side and operator | `RightHandSide`, `PreconditionerSetup`. | `advect_face`, `coupling`, `gas_feedback` |
| solve for E | BiCGStab with a multigrid cycle (`VCycle`) before each use of the operator (`ApplyOperator`). | `solver_tol`, `solver_maxit`, `solver_mg_levels` |
| gas temperature | A Newton step in each cell. | `newton_tol`, `newton_maxit` |
| cell F | The flux of a cell follows from its own row, with the radiation pressure on its faces (`HrPi`), so the momentum that the light loses is what the gas gains. | |
| changes settled | E and the gas velocity change by less than the tolerance, or by no more than round-off. | `newton_tol`, `newton_conv_max`, `newton_dv_tol` |
| write-back | E, fluxes, gas and slopes. `HrFaceF` gives each face the flux that moved E; `WbFct` limits these fluxes so that E stays above its floor. | |
| books | Energy and momentum of the solve (`HrBooks`), angular momentum and the energy through the ends (`rad_vet_ledger.cpp`). | |

## 3. The closure and the rays

![The closure and the rays](figures/flow/closure.svg)

The closure tells the solve how the light in a cell is spread over directions. It comes from light
that is followed along straight lines. That is the costly part, so a step does it once.

| when | walks along the lines |
|---|---|
| two-stage step | One. Stage 1 continues the moments of the last two steps in time (`ClosureExtrap`). Stage 2 walks the lines in its second pass (`ClosureIterate`), from the light of the last two steps (`HrTdBdfVec`). |
| two-stage step without two old steps | Two, one in each stage: the second step of a fresh run and the step after a backward-Euler step (`HrTdLateReady`, `HrTdStage1Vec`). |
| backward-Euler step | One, once the step is accepted (`HrTdAccept`). |
| first step | Two: the steady light of the start state (`PredictState`, `LcTdInit`), and that of the accepted step. With `time/dt_retry` the first step is repeated with the closure of its own end until that no longer changes (`ClosureRedo`). |
| steady start | Two in each pass (`SteadyStart`). |

## 4. The lines of light

![The lines of light](figures/flow/lines.svg)

One line crosses many cells and serves all of them. The set of lines and its tables are made once.
Each build then takes the cells' opacity and source, walks all lines, and adds their light up in the
cells and on their faces.

Light needs time to cross the mesh. For each stretch of a line the code keeps how far its light lags
behind the steady light, for the last two steps. A restart file holds these numbers.

The walk and the sums are one code for spherical polar, the cubed sphere and Cartesian boxes. What
differs is which lines there are, which cells they cross, and how a line's copies are placed on the
mesh by its symmetry (green boxes; `LcStep` in `lc_cells.hpp`).

## 5. Which file calls which

![The files of the module](figures/flow/map.svg)

The numbers give the order within one solve.

## 6. Files

Paths are relative to `src/rad_vet/`.

| file | what |
|---|---|
| `rad_vet_tasks.cpp` | The task list; one solve as named steps |
| `rad_vet.cpp`, `rad_vet.hpp` | Constructor; the class |
| `rad_vet_newdt.cpp` | The time step; the signal speed that the gas sees |
| `rad_vet_phase.hpp`, `rad_vet_realloc.hpp` | Names of phases for a profiler; names of arrays that are made larger |
| **`params/`** | **Input keys** |
| `params/rad_vet_params.cpp`, `params/rad_vet_params_matter.cpp`, `params/rad_vet_params_closure.cpp`, `params/rad_vet_params_implicit.cpp` | Keys of the scheme and the check of unknown ones; of the matter; of the rays; of the implicit solve and its stages |
| `params/rad_vet_defs.hpp` | Array slots, key values, small structs |
| **`solve/`** | **The implicit solve** |
| `solve/rad_vet_imex.cpp` | The stages of a step, backward Euler, the way back after a failed stage |
| `solve/rad_vet_steady.cpp` | The steady start |
| `solve/rad_vet_passes.cpp` | The passes of a solve in the order they run |
| `solve/rad_vet_rhs.cpp`, `solve/rad_vet_rhs_faces.hpp` | Start of a stage, right-hand side; its kernels over the faces (compiled in `solve/rad_vet_rhs_faces_any.cpp` and `solve/rad_vet_rhs_faces_star.cpp`) |
| `solve/rad_vet_facecoef.cpp` | Coefficients of the faces |
| `solve/rad_vet_solver.cpp`, `solve/rad_vet_precond.cpp` | BiCGStab and the operator; multigrid and the lines along x1 |
| `solve/rad_vet_newton.cpp` | Temperature and velocity of the gas in a pass |
| `solve/rad_vet_flux.cpp`, `solve/rad_vet_flux_rows.cpp`, `solve/rad_vet_flux_faces.cpp` | The fluxes of a given E: cells, faces, books (device functions: `solve/rad_vet_flux.hpp`, `solve/rad_vet_flux_rows.hpp`) |
| `solve/rad_vet_seam.cpp`, `solve/rad_vet_layers.cpp` | Faces that two MeshBlocks or panels share; faces between layers of different resolution |
| `solve/rad_vet_update.cpp`, `solve/rad_vet_update_cell.cpp`, `solve/rad_vet_update_cell.hpp`, `solve/rad_vet_update_faces.hpp` | Write-back of a solve; its large kernels (the faces' compiled in `solve/rad_vet_update_faces_any.cpp` and `solve/rad_vet_update_faces_star.cpp`) |
| `solve/rad_vet_verdict.cpp` | Whether a solve and a new state are accepted |
| `solve/rad_vet_args.hpp`, `solve/rad_vet_rows.hpp`, `solve/rad_vet_faces.hpp` | Device functions: what the kernels read, the operator's rows, the faces (`solve/rad_vet_face_geom.hpp`, `solve/rad_vet_face_weights.hpp`, `solve/rad_vet_face_stress.hpp`, `solve/rad_vet_face_flux.hpp`) |
| **`closure/`** | **The closure from the rays** |
| `closure/rad_vet_closure.cpp`, `closure/rad_vet_closure_redo.cpp` | Closure of a stage, its line in time, cells without rays; the first step's repeats |
| `closure/rad_vet_closure_trace.cpp` | One build of the rays, as the closure sees it |
| `closure/rad_vet_closure_rays.cpp` | The ray cut: below it the closure is the diffusion limit |
| `closure/rad_vet_closure_td.cpp` | The old light: made, kept, accepted, restarted |
| `closure/rad_vet_closure_local.cpp`, `closure/rad_vet_closure_local.hpp` | M1 and flux-limited diffusion in the rays' place, for comparison ([CLOSURES.md](CLOSURES.md)) |
| `closure/rad_vet_closure.hpp`, `closure/rad_vet_moments.hpp` | Device functions: Levermore's factor and the ends' ghost zones; moments |
| **`closure/rays/`** | **The lines of light** |
| `closure/rays/ray_build.cpp`, `closure/rays/ray_source.cpp`, `closure/rays/ray_segment.hpp` | One build of the rays; opacity and source of the cells; the weights of a piece of a line |
| `closure/rays/ray_setup.cpp`, `closure/rays/ray_setup_cart.cpp` | What the ends of the mesh send in: baths, beams |
| `closure/rays/lc_setup.cpp`, `closure/rays/lc_tables.cpp`, `closure/rays/lc_made.hpp` | The lines, made once; their tables on the device; what the steps hand on |
| `closure/rays/lc_geo.hpp`, `closure/rays/lc_march.hpp`, `closure/rays/lc_box.hpp` | Which lines a sphere has; a line's way through its cells; both for a Cartesian box |
| `closure/rays/lc_edges.cpp`, `closure/rays/lc_ends.cpp` | The shells that lines start from; mirrors and a periodic x1 |
| `closure/rays/lc_pass.cpp`, `closure/rays/lc_batches.cpp`, `closure/rays/lc_memory.cpp` | One build by the lines; the order of the walk; the working memory |
| `closure/rays/lc_source.cpp`, `closure/rays/lc_shared.cpp`, `closure/rays/lc_shell.cpp` | The source on the lines' cells; its values shared at faces and edges; the star of the shells' mean gas |
| `closure/rays/lc_walk.hpp`, `closure/rays/lc_along.hpp`, `closure/rays/lc_book.hpp`, `closure/rays/lc_tally.hpp` | The walk; one crossing of a cell; the sums in cells and on faces (compiled in `closure/rays/lc_sp.cpp`, `closure/rays/lc_cs.cpp`, `closure/rays/lc_cart.cpp`) |
| `closure/rays/lc_lag.cpp`, `closure/rays/lc_stretch.cpp`, `closure/rays/lc_restart.cpp` | The light in flight; the stretches that hold it; its restart record |
| `closure/rays/lc_ranks.cpp`, `closure/rays/lc_ranks.hpp`, `closure/rays/lc_closure.cpp` | Lines and sums over the ranks; moments of the MeshBlocks' cells and faces |
| `closure/rays/lc_data.hpp`, `closure/rays/lc_cells.hpp`, `closure/rays/lc_state.hpp` | The lines' data; their cells on each mesh; a cell as the walk reads it |
| **`matter/`** | **The gas side** |
| `matter/rad_vet_opacity.cpp`, `matter/rad_vet_opacity.hpp`, `matter/rad_vet_kirch.hpp` | Opacity of the gas; the laws; the optical depth where the opacity changes on the way |
| `matter/rad_vet_gas.cpp`, `matter/rad_vet_ekinpay.hpp` | The gas after the solve; floors and who pays for them |
| `matter/rad_vet_advect.cpp` | The velocity that carries E through a face, and the work of the radiation pressure |
| `matter/rad_vet_reference.cpp` | The force of the star at rest, taken off before the gas feels it (`force_reference`) |
| `matter/rad_vet_fluid.hpp`, `matter/rad_vet_signal.hpp`, `matter/rad_vet_momentum.hpp` | Device functions: `<hydro>` or `<mhd>` by one name (`FluidRef`); the signal speed; momentum |
| **`grid/`, `limits/`, `io/`** | **Mesh, limiters, records** |
| `grid/rad_vet_init.cpp`, `grid/rad_vet_geometry.cpp`, `grid/rad_vet_memory.cpp` | Arrays; checks and set-up for each mesh; the memory that solve and rays share |
| `grid/rad_vet_bvals.cpp`, `grid/rad_vet_halo.cpp`, `grid/rad_vet_reduce.hpp` | Ghost zones; sums over the mesh |
| `limits/rad_vet_fct.cpp` | Limited face energy fluxes |
| `io/rad_vet_ledger.cpp`, `io/rad_vet_restart.cpp` | Books, timers and reports; restart records |
| `io/rad_vet_dtretry_visit.hpp` | What a checkpoint holds; made by `tools/dtretry_gen.py` ([BUILD.md](BUILD.md)) |

Outside the module: `driver/driver.cpp` (the step), `driver/dt_retry.cpp` (checkpoint),
`utils/imex_sdirk2.hpp` (the two stages' numbers), `utils/repro_sum.hpp` (sums that do not depend on the
layout), `utils/x1_rows.hpp` (MeshBlock rows along x1), `utils/host_pump.hpp` (copies to the host behind
the kernels), `reconstruct/wb_wall.hpp` (the wall cell's slope), `hydro/hydro_mergelat.cpp` (merged
lateral cells), `bvals/physics/rad_vet_bcs.cpp` (boundary conditions), `mesh/mesh_layers.cpp` (layered
meshes). The stars: `pgen/star_vet.cpp` and `pgen/star_vet_*.cpp`.

The charts are drawn from the Mermaid sources in `docs/vet_clean/figures/flow/` by `flow.py --render`.
`flow.py --check` fails when a function, file or key named in a chart or on this page does not exist, or
when a file of the module is missing from the table above.
