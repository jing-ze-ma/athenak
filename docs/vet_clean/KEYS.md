# Input keys of the VET radiation scheme

This page lists the keys a user sets for a run: the scheme, the rays, the time step, the
boundaries, opacities and units, the layout mode, and output. The production values are those
of the older star templates in `inputs/stars/` (`star_bsg`, `star_m35mms`, `star_t9l62`:
3-D spherical-polar wedges, one MeshBlock along x1, fixed rays, problem generator
`star_vet`), or, where a row says `prod:`, those of the four production decks in
`inputs/stars/prod/` (t9l62, bsg, m35mms, m35zams). Solver internals and keys without effect are listed only by name in the
appendix. A full sphere with poles or a stretched theta under the rays are in the
code but no deck or test covers them ([SCHEME.md](SCHEME.md), "In the code but not tested").

Columns: **default** is the value the code uses when the key is absent; **production** is
the value in the templates (`all:` when the three agree, `prod:` the production decks); **read in** is the file and
function that read the key (paths relative to `src/`).

The start-up log prints every default it applied together with the reason, e.g.
`(default on spherical polar)`. A fresh
`star_vet` start on spherical polar or the cubed sphere also sets `<hydro>` (or `<mhd>`)
`wellbalance_dynamic = wb_x1 = true`, `wb_option = polytropic`, `dfloor_keep_velocity = true`
(hydro) and `<rad_vet>` `force_reference = wb_level`, `steady_init = steady`
(`pgen/star_wb_defaults.cpp`).

## The restart rule

A restart is started with `athena -r <file>.rst [-i <deck>] [block/key=value ...]`. The
parameters are put together in this order (`main.cpp`):

1. the input block **stored in the restart file**;
2. the `-i` deck, if given: every key it names replaces the stored value;
3. the command line: every `block/key=value` replaces the value so far. A key that
   is not in the deck (or the stored block) is added, and the code prints a `### NOTE`. On a
   **fresh** start such a key that the code never reads (a typo) stops the run after the
   first cycle (FATAL); a block that does not exist stops it at once. An unread key of a deck
   prints a `### WARNING`. Every FATAL flushes the output and leaves by `MPI_Abort`
   (`std::_Exit` without MPI; `FatalExit` in `main.cpp`).

**On a restart, a key that is not given in the deck or on the command line takes the value
stored in the restart file, not the code default.** When a `-i` deck is given, each such key whose stored value differs from the code default prints one `CLEAN WARNING restart: block/key = value from the restart file (code default d; the deck does not name it)` after the first cycle; the value is still used (name the key in the deck to choose; a restart without `-i` prints none). Restart files of older codes are not supported ([Removed keys](#removed-keys)).

Example: a restart file had stored `solver_maxit = 400` from an earlier deck. The default
is 200, but the restart runs with 400 when the new deck does not name the key.

Rules:

- The decks name only what differs from the default, so `-i <deck>` does not replace the
  other stored values: name on the command line each key a file stores differently. The grid keys
  (`<mesh>` x1min..x3max, nx1..nx3, nghost, the stretch keys and `<meshblock>` nx1..nx3)
  must stay as the file was written: a change is FATAL.
- `athena -r <file>.rst -i <deck> -n` prints the merged parameter list and quits (keys the
  modules add later are not shown).
- After the first cycle the code prints `### WARNING: N input parameter(s) were never read by
  the code`: a key there is a typo or a key this build does not have.

- The `<rad_vet>` keys `clean_*` lost "clean" (one method is left); the old names are
  removed keys. Log tags (`CLEAN cycle`, `CLEAN WARNING`, `clean_init steady pass`) are
  unchanged. The block `<rad_m1>` and the output variables `m1`, `m1_*` are still read as
  `<rad_vet>`, `vet`, `vet_*` (production decks name them).

Rows marked "hydro only" have no `<mhd>` form: the key named under `<mhd>` stops the run
(`merge_lat_rc`; `fofc_retest` is hydro only too). Rows marked "also `<mhd>`" take the same
key, default and form under `<mhd>`.

## Scheme selection

There is one scheme: E and the cell flux vector F are the state, the face fluxes take the
half ranges of the rays, and the rays are time dependent, stepped with the SDIRK2 stages of
the moments (backward Euler under `time_scheme = be`) from a static start ([SCHEME.md](SCHEME.md)). The keys that chose other forms
(`hrflux*`, `csc*`, the face-flux solve and its bounds) are removed ([Removed keys](#removed-keys)).

| key | meaning | default | production | read in |
|---|---|---|---|---|
| `hydro/reconstruct`, `mhd/reconstruct` | Reconstruction of the fluid sweeps (`dc`, `plm`, `ppm4`, `ppmx`, `wenoz`) on Cartesian meshes and in the cubed sphere's lateral sweeps (its radial sweep is the grid PLM). On spherical polar every sweep is the grid PLM, and with `wb_dirs = all` the well-balanced PLM: there a value other than `plm` stops the run (FATAL). `wb_x1`, `wb_rho`, `wall_wb_onesided` set without `wellbalance_dynamic = true`, `wb_guard_ideal` / `wb_clamp_ideal` with a general EOS, `mhd/fofc_rsolver = hlle` without `fofc`, `mhd/polar_emf_diss` without `use_polar_boundary` stop the run too (they would not act). `time/dt_retry_views = all` stops the run on the cubed sphere (its retried step differs at a ray-set change). | `plm` | not named | `hydro/hydro.cpp`, `mhd/mhd.cpp` |
| `hydro/wall_wb_onesided`, `mhd/wall_wb_onesided` | The cell at a closed x1 wall (reflecting, inner or outer; or a user inner face that a problem generator closes) reconstructs its deviation from the hydrostatic background one-sided, towards the interior, with the mean of the gradient seen from the wall cell's background and from its neighbour's. A real deviation passes at second order, also at the smooth extremum every wave has at a closed wall (no limiter); the mismatch of the two hydrostatic walks (truncation error, opposite signs) cancels to leading order. SCHEME.md, section 4. `false`: the ghost's plain limited slope, which leaves a stationary odd-even velocity at the wall (tests only). | `true` with `wb_x1` | `true` | `reconstruct/wb_wall.hpp` |
| `hydro/wb_ext_ref`, `mhd/wb_ext_ref` | Well-balanced x1 PLM at a local extremum of p or e: `true` keeps the background where the background turns round the same way (gas at rest where the radiation force crosses gravity); `false` falls back to plain PLM at every extremum. Not with `wb_plm_smooth` (FATAL). | `false` | not named | `eos/eos.cpp` |
| `hydro/wb_ext_keep`, `mhd/wb_ext_keep` | Well-balanced x1 PLM: `true` reconstructs background + limited deviation in every cell, so an extremum of p or e no longer drops the background at once (a jump of the face pressure of order rho g dx); a negative face still takes plain PLM. Not with `wb_ext_ref` or `wb_plm_smooth` (FATAL). | `true` on a fresh start with `wellbalance_dynamic` and without `wb_plm_smooth`, `wb_ext_ref`; `false` on a restart whose input has no key | `true` | `eos/eos.cpp` |

## Rays

| key | meaning | default | production | read in |
|---|---|---|---|---|
| `rad_vet/ray_jiang_lean` | The ray scheme on 3-D spherical polar: the 126 GLL directions held at their local (mu, psi) index in each cell's frame (e_r, e_theta, e_phi), each foot read at the same index, the curvature as Jiang's (2021) first-order upwind angular flux taken at the foot, the mu term by the exact vacuum map (Jiang's ray on the plain sweep; [RAY_JIANG.md](RAY_JIANG.md), its own keys there). `false`: the global-direction rays (the sets below). Not with `ray_local` (FATAL). | `true` on 3-D spherical polar with rays and no `ray_local` (a startup line gives the effective set); off elsewhere | the four stars: on (unnamed) | `rad_vet/params/rad_vet_params_closure.cpp` (constructor) |
| `rad_vet/ray_local`, `ray_book_local` | The fallback ray scheme: local-frame rays with semi-Lagrangian angular advection (`ray_local`, [RAY_LOCAL.md](RAY_LOCAL.md)) and their books (`ray_book_local` with `ray_book`, [RAY_BOOK.md](RAY_BOOK.md)); its candidate set (`ray_local_mu = 3`, `ray_local_table`, the five keys of `BookLocalDefaults`) named as the test RBLc names it. 3-D spherical polar wedges with periodic walls. | `false` | not named | `rad_vet/params/rad_vet_params_closure.cpp` (constructor) |
| `rad_vet/vet_gd_gl_nmu`, `vet_gd_gl_nphi`, `vet_gd_gl_stagger` | Product direction set: nmu Gauss-Legendre polar nodes times nphi azimuths, alternate rings shifted with `stagger`. 2 pi/nphi must divide the phi extent (FATAL otherwise), except on a 3-D spherical-polar wedge, whose walls are mirror-paired (below). Takes precedence over the other sets. | 7, 18, `true` on a fresh 3-D spherical-polar run; else `vet_gd_geo = 3` (3-D) | all: 7, 18, `true` (126 directions) | `rad_vet/params/rad_vet_params_closure.cpp` (constructor) |
| `rad_vet/vet_gd_geo` | Geodesic set, 10 n^2 + 2 directions. | 3 when no set is named | not named | `rad_vet/params/rad_vet_params_closure.cpp` (constructor) |
| `rad_vet/vet_sc_set` | Cartesian meshes: `gd` sweeps the global direction set of the curved meshes (`vet_gd_gl_nmu`, `vet_gd_gl_nphi`, `vet_gd_gl_stagger`, `vet_gd_ls` or `vet_gd_geo`; with none named the geodesic set 4, 162 directions) with its pole on x1, instead of the double-Gauss set about x1. Replaces `vet_ring` (FATAL with it); a mirrored x1 end needs a set with x1 mirror pairs (FATAL otherwise). Read only when named. | double-Gauss set about x1 | not named | `rad_vet/closure/rays/sc_cart_setup.cpp` (constructor) |
| `rad_vet/vet_gd_rotate_dt` | Turn the direction set every dt_rot of physical time (`auto` = min(L/c, tlim/16), L the domain's x1 extent, recorded as a number; 0 = fixed set). | `0` (a fixed set) on every mesh | all: `0` | `rad_vet/closure/rays/sc_directions.cpp` (`VetRotInit`) |
| `rad_vet/vet_scatter` | Split the opacity into absorption and electron scattering in the ray source (Ma et al. 2026, eq. 7). Changes only the rays' source function. | true with table opacity and the rays | all: `true` | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/vet_scatter_kappa_e` | Electron-scattering opacity: `const` or `eos` (from the EOS ionisation). | `eos` with a tabulated EOS; `const` otherwise | all: `const` | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/rays_td_init` | Start of the time-dependent rays' state I^0 on a fresh run (the older name `hrflux_rays_td_init` is read as it, NOTE). `static`: the first build's steady sweep of the start state (a radiation field already in equilibrium with the gas: stars, production; IDORT's `IdortInitMode 2`). `local`: I^0 = the cell's E, isotropic (max(E, 0)), so a switched-on source or a set-up pulse starts from the given field (time-evolving tests: bubbles, beam switch-on, breakout, radiation pulses; IDORT's `IdortInitMode 0/1`); its first steps carry a one-off start error, so a fixed-dt ladder from t = 0 measures order ~1 (deck D: 0.8-0.96, `order_time` keeps `static`). A restart file holding I^n starts from it either way; one without I^n (an older code's) starts the rays from its state by the named form (NOTE). Any other value: FATAL. | `static` | all: `static` (not named) | `rad_vet/params/rad_vet_params_closure.cpp` (`ReadClosureKeys`) |
| `rad_vet/ray_rst_light` | A restart file whose rays' old light belongs to other directions than this run's rays (`ray_jiang_lean` switched), or does not say which (files of codes before 12-19): `stop`: FATAL with the keys to name; `drop`: that light is not read and the rays start as from a file without any (`rays_td_init`). A file of the run's own directions is always read, so the key may stay named. A Cartesian mesh too (its lean set against its other sets); its files from before 12-23 count as files that do not say. | `stop` | not named | `rad_vet/params/rad_vet_params_closure.cpp` (constructor) |

One ray build per cycle (SCHEME.md, section 5): stage 1 takes the moments' line through
the last two t^{n+1} closure sets, stage 2's own sweep is the rays' BDF2 step from I^n,
I^{n-1}; a cycle without that history (the first, a restart file without I^{n-1}) sweeps
both stages.  (`closure_builds = 2`, the stage-2 sweep of every stage, and
`closure_one = early` were removed.)

A rotating set (`vet_gd_rotate_dt` > 0 or `auto`) runs one form, with no further key: one set
per interval, turned at the end of a step (the steps are fitted to the interval), the stored
intensities interpolated onto the new directions. Spherical polar turns the set about the polar
axis, the cubed sphere about a new axis each time. Nothing is averaged over the sets; the keys of
the former averages are removed (below).

The wedge rule: on a 3-D spherical-polar wedge with a phi wall the set is turned to have a
mirror plane on the wedge centre, the two walls' maps are mirror images and the seam face is
taken in both frames; on a theta-periodic wedge the theta seam face's other side is its exact
equatorial mirror. Both are always on where they apply (the former keys
`vet_gd_wall_sym`, `vet_gd_theta_seam_sym` are removed). A theta-periodic wedge must be
centred on the equator, with no 3-D set rotation, and the set must be mirror-symmetric about
the equator (e.g. Gauss-Legendre with odd nmu; FATAL otherwise). A set turning about z on
a phi wedge needs a wedge of whole azimuthal periods of the set (Gauss-Legendre: 360 deg /
nphi; FATAL otherwise).

## Time integration, time step and retries

| key | meaning | default | production | read in |
|---|---|---|---|---|
| `time/integrator` | Hydro integrator; must be `rk2` (the explicit part of the IMEX scheme). | `rk2` | all: `rk2` | `driver/driver.cpp` (constructor) |
| `time/kinematic_momentum` | With `evolution = kinematic` (`rsolver = advect`): `velocity`: the gas keeps its velocity (viscosity still changes it) and its momentum goes with the advected density, on every mesh (Cartesian, spherical polar, cubed sphere); `flux`: the advect solver's flux of the face-normal momentum alone, which piles up mass where the velocity turns across cells. Read only when named | `velocity` | - | `driver/driver.cpp` (constructor), `hydro/hydro_update.cpp` (`KinematicMomentum`) |
| `time/cfl_number` | Courant number of the hydro step (per direction); the radiation enters dt by `rad_signal_speed` where it is trapped. | 0.3 on a fresh VET run | all: `0.3` | `mesh/build_tree.cpp` |
| `hydro/merge_lat_rc`, `merge_lat_f` | (hydro only; 3-D spherical polar or cubed sphere.) Merged lateral cells of the gas: cells below the radius r_1 (list r_1,r_2,... increasing) take one value per group of f x f lateral cells (list f_1,f_2,...) after every stage, and the Courant condition takes the group's width. The grid and the radiation stay fine (`merge_lat_rad = true` merges E and F too). f divides the MeshBlock's nx2, nx3. FATAL with layers, refinement, `<mhd>`, `mesh/polar_ring_avg`. SCHEME.md, section 3. | off | prod: t9l62, m35zams `x1min`, `2`; m35mms `x1min`, `4` | `hydro/hydro_mergelat.cpp` |
| `hydro/merge_lat_mom` | (hydro only.) Group value of the merged lateral cells (`merge_lat_rc`): `radial` keeps M, E, sum V m_r and L_x, L_y, L_z of every group to round-off and a spherically symmetric state unchanged; where uniform density would cost more kinetic energy than the group has, part of the density contrast stays (no momentum is dropped, thermal energy > 0 if it was before). `rigid`: the old Cartesian rigid field, which drops the group's rotation (L lost) where it exceeds half of the thermal energy. `merge_lat_blockend` (`exchange`, also on a restart whose file lacks it, NOTE; `flat`: the old rule, which depends on the MeshBlock layout). `MLATDIAG`: `nfb` (radial: groups without thermal energy before the merge, left to the C2P floors), `amin` (smallest merged share). `radial` records `merge_lat_state` in the restart file. A running `rigid` star restarted as `radial` re-averages its groups in the first step: its kinetic energy changes there once. | `radial`, also on a restart whose file lacks it (a NOTE in the log; name `merge_lat_mom=rigid` to keep the old) | bsg, RSG cs: not set | `hydro/hydro_mergelat.cpp` |
| `hydro/merge_lat_one` | (hydro only; needs `merge_lat_rc`.) `true`: a merged group is ONE cell of the radiation solve too: one E, one gas temperature, one momentum change and one stage slope per group (the system is projected on the groups, P A P E = P B with the volume mean P), so the merged cells keep second order in time. `false`: the solve sees the single cells and the gas is averaged after it (first order in time inside the groups). Nothing is added to restart files. | `false` (read only when named) | t9l62, m35mms, m35zams: `true` | `solve/rad_vet_newton.cpp` (`MlatSolve`) |
| `hydro/dt_floor_courant` | (also `<mhd>`.) Floor gas (rho < `rad_vet/floorcap_rho`) takes dt <= C / sum_d (abs(v_d) + c_d)/h_d (one Courant bound on the sum of the directions) instead of `cfl_number` per direction, so a floor atmosphere does not set dt; FATAL without `floorcap_rho`. `DTREP` prints `floor=1` for such a binder. Time step only. | 0.6 with `floorcap_rho`, else 0 (off) | all: `0.6` | `hydro/hydro.cpp` |
| `hydro/rad_signal_speed_diff` | (also `<mhd>`.) With `rad_signal_speed = true`: the radiation term of the signal speed weighted by 1 - exp(-x), x = tau_d c_eq / c the grid-scale trapping parameter; untrapped radiation (x << 1) does not limit dt. Time step only (accuracy; at cfl 0.3 stability does not need the radiation term). | true with `<rad_vet>` and `rad_signal_speed` | all: `true` | `hydro/hydro.cpp` |
| `hydro/rad_signal_speed_phase` | (also `<mhd>`.) With `rad_signal_speed_diff = true`: that weight is 1 - exp(-x^2), the in-phase (restoring) part of the radiation-pressure perturbation; the linear weight also counts its damping part, which grows as rho^-1/2 in thin gas. Same weight at x = 1, larger for x > 1. Time step only. Needs `rad_signal_speed` and `rad_signal_speed_diff` (FATAL otherwise). | true with `rad_signal_speed_diff` | all: `true` | `hydro/hydro.cpp` |
| `problem/mlt_src_time` | Time of the MLT source (`mlt_flux_frozen`: the ramp w(t), the `adaptive` closure's F_sub): `stage` takes it at the time of each implicit stage (second order), `start` at t^n for the whole step (first order; under `sdirk2` dt/2 late). A frozen flux without a ramp is the same either way. A restart file that stores `start` keeps it unless `stage` is named; the first step after the switch of an `adaptive` or `pressure` run takes the target of t^n for both ends (NOTE). | `stage` (a restart file without the key too, NOTE) | none of the templates has an MLT flux | `pgen/star_vet.cpp` |
| `rad_vet/time_scheme` | `sdirk2`: two implicit stages per step (Alexander's SDIRK2) with the Heun hydro, second order (the slope-limited exchange where the gas-radiation exchange is stiff); `be`: one backward-Euler solve per step after the hydro stages (first order; the sdirk2 path's backward-Euler step, on every mesh and integrator). | fixed by the integrator, not a choice: `sdirk2` with integrator rk2 (every mesh, polar boundaries too), `be` otherwise; named with the other value: FATAL, stored with it: NOTE | all: `sdirk2` (the templates no longer name it) | `rad_vet/params/rad_vet_params_implicit.cpp` (`ImplicitInit`) |
| `rad_vet/steady_init` | `steady`: before step 1 the radiation is relaxed to the scheme's steady solution in the given gas; `given`: start from the given field. | `given` (star_vet: `steady`) | all: `steady` | `rad_vet/params/rad_vet_params.cpp` (constructor) |
| `rad_vet/steady_tol`, `steady_n` | Tolerance and pass limit of the steady start (its pseudo time step: 1e6 x the domain's light-crossing time, or `problem/star_ic_equil_dtfac` with `star_ic_equil`). With `star_ic_equil` on a fresh start a `steady_n` below its default is FATAL. | 1e-11 (1e-8 on a fresh star_vet start), 40 or 50 (problem dependent) | all: not named (1e-8 by default) | `rad_vet/params/rad_vet_params.cpp` (constructor) |
| `time/dt_retry` | A cycle whose implicit solve fails (not converged, non-finite, unpaid floor energy) is undone and taken again with a smaller dt. Bitwise: a retry restores the full cycle. | true | all: `true` | `driver/dt_retry.cpp` (`DtRetry`) |
| `time/dt_retry_fac` | dt factor of a retry. | 0.5 | all: `0.5` | `driver/dt_retry.cpp` (`DtRetry`) |
| `time/dt_retry_regrow`, `dt_retry_regrow_slow`, `dt_retry_regrow_hold` | After a cut, the dt cap grows back by `regrow` per accepted cycle after `hold` cycles; an episode that fails again under its cap grows by `regrow_slow`. Every capped cycle prints a CLEAN NOTE (user.hst `dt_capped`). The old `dt_retry_grow`, `dt_retry_ngood` are no longer read (CLEAN NOTE). | 2, 1.25, 0 | all | `driver/dt_retry.cpp` (`DtRetry`) |
| `time/dt_retry_force_cycle`, `dt_retry_force_fac` | Testing: force one retry at this cycle with this factor (the `dt_retry` test). | off | not named | `driver/dt_retry.cpp` (`DtRetry`) |
| `time/dt_retry_force_stage`, `dt_retry_force_be` | Testing, with `dt_retry_force_cycle`: the failure is forced after this implicit stage (1 or 2) of the cycle, not at its end; `dt_retry_force_be = true`: as a failed stage, so that backward Euler redoes the step without a retry. | 0, false (read only when named) | not named | `driver/dt_retry.cpp` (`ForceStage`) |
| `rad_vet/dbg_inf` | Testing: the first stage-1 write-back of this cycle gives one cell a non-finite E iterate. The E floor never raises a non-finite E; the stage is rejected and redone (the `inf_reject` test). | off | not named | `rad_vet/params/rad_vet_params.cpp` (constructor) |

## Boundaries

| key | meaning | default | production | read in |
|---|---|---|---|---|
| `rad_vet/implicit_bc_x1min`, `implicit_bc_x1max` | Radiation x1 boundaries: `marshak`, `outflow`, `reflect`, `periodic`, and on x1 an imposed `flux`. The ray sweep needs `x1max = marshak` or `reflect`. | `auto` (from the mesh boundary); star_vet with `implicit_flux_x1min`: x1min `flux` | all: `flux`, `marshak` | `rad_vet/params/rad_vet_params_implicit.cpp` (`ImplicitInit`) |
| `rad_vet/implicit_flux_x1min` | Flux through the inner face (= L/(4 pi r_in^2) for a star). | 0 | per deck | `rad_vet/params/rad_vet_params_implicit.cpp` (`ImplicitInit`) |
| `rad_vet/implicit_flux_x1max` | Incoming bath at the outer Marshak face (0 = vacuum). | 0 | all: `0.0` | `rad_vet/params/rad_vet_params_implicit.cpp` (`ImplicitInit`) |
| `mesh/ix1_bc` ... `ox3_bc` | Hydro boundaries (the templates: `user` in x1, `periodic` in theta and phi). `ix2_bc` = `ox2_bc` = `polar` needs `use_polar_boundary = true`, which needs both on spherical polar (FATAL otherwise). | required | see the decks | `mesh/mesh.cpp` |
| `problem/star_damp_n` | star_vet damping layer at the inner wall (hydro only; on when > 0): N, the buoyancy frequency at the wall [1/time]. Damps the momenta and the sideways deviations of rho and E, not the shell means (SCHEME.md, section 4). | off | prod: bsg `3.0e-5`, t9l62 `2.17e-5`, m35mms `1.21e-4`, m35zams `3.74e-4` | `pgen/star_vet.cpp` (`StarDampSetup`) |
| `problem/star_damp_gmax` | Largest damping rate, at the wall, in units of `star_damp_n`. | 3 | prod: bsg `1`, others `3` | as above |
| `problem/star_damp_d`, `star_damp_l` | Depth of the layer in radial wavelengths of a gravity wave of degree `star_damp_l` at half the buoyancy frequency. Not used with `star_damp_head`. | 1.5, 16 | prod: bsg `1.5`, `16` | as above |
| `problem/star_damp_head` | The layer is exactly the attached cells (`mesh/x1_head_*`). | false | prod: t9l62, m35mms, m35zams `true` | as above |
| `problem/star_bc_outer` | star_vet top x1 ghosts: `outflow` (the edge cell's rho, eint, v_t copied, v_r copied where it points out, 0 where it points in; `star_bc_outer_r2 = true`: rho ~ r^-2 where it points out), `noinflow` (the scaled initial profile, v_r copied where it points out, mirrored where in), `hse` (the edge cell walked out in hydrostatic balance). `problem/star_bc_names = 2` is recorded on every start (the names of older files: restart table above). | `noinflow`; star_vet with `<rad_vet>` on a fresh start: `outflow` | all: `outflow` | `pgen/star_vet.cpp` (`StarBC`), `pgen/star_wb_defaults.cpp` |

Transverse Marshak faces are not supported by the ray sweep (FATAL).

## Opacity, units and coupling

| key | meaning | default | production | read in |
|---|---|---|---|---|
| `problem/star_nfine`, `star_ic_cols`, `star_ic_rad` | star_vet initial column: points of the fine radial grid the file is resampled on; columns read from the file (5: r rho eint F_r E, a relaxed E; 4: E = a T^4); `file` takes the file's E, `sph1d` replaces E above the photosphere by the 1-D grey transfer solution. | 16384, 4, `file`; a fresh start: 262144 (with `<rad_vet>`), the column count of the file's first data line (5 when >= 5), `file` with 5 columns, `sph1d` with 4 and `opacity = table` | all: 262144, 5, `file` | `pgen/star_vet.cpp` (`UserProblem`), `pgen/star_wb_defaults.cpp` |
| `problem/star_ic_balance`, `star_ic_balance_t` | star_vet start: the column adjusted so that it balances on the grid. `newton`: density and temperature of all cells below the anchor (`star_ic_balance_tau` = 3 optical depths under the top) solved together; `diffusion`: marched inward; `column`: T of the file, density only. SCHEME.md, section 4. | a fresh start with `<rad_vet>`: `true`, `newton`; else `false`, `column` | prod: default | `pgen/star_vet_column.cpp` (`StarBalance`) |
| `problem/star_ic_balance_pin` | With `newton`, what is kept from the column: `rho` (the wall's density; T of the anchor free), `T` (the wall's T), `wall` (both), `anchor` (density and T of the anchor; the wall free). | `rho` | prod: `anchor` | as above |
| `problem/star_ic_aref_share` | The balance takes a cell's radiative acceleration as the run's write-back applies it, not the plain mean of its two faces. Use it with `pin = anchor`. | false (read only when named) | prod: `true` | as above |
| `problem/star_ic_balance_ghost` | With `newton`: the inner ghost cells follow every iterate, which balances the first face above the wall. | false (read only when named) | prod: t9l62, m35mms, m35zams `true` | as above |
| `problem/star_ic_equil`, `star_ic_equil_maxit` | star_vet start: rounds of relaxing the radiation in the given gas, measuring its force on every cell and integrating the density again from the wall outward, until both residuals are below `star_ic_equil_tol` (1e-9 g); not converged after `maxit` rounds: FATAL, unless `star_ic_equil_last_march`. Two rounds in a row with a residual above the first round's: FATAL (the rounds diverge), except in the last round of `star_ic_equil_last_march`; the rounds' changes of rho and T are printed only. With `mlt_flux_frozen` (then `mlt_closure = adaptive` is required, FATAL otherwise) the relax holds the gas T of the start and each round makes the frozen MLT scaffold the complement of the code's radiative flux, F_MLT = (L_in - L_rad)/area on every x1 face where L_rad < L_in; cells without it on both faces are released to radiative equilibrium (radiative equilibrium under the column's T-independent F_MLT sends an RSG envelope to a 24500 K plateau and the rounds apart). Without `mlt_flux_frozen` nothing is held. `rad_vet/steady_n` named below its default: FATAL (the rounds need the converged relax). | false, 10 | prod: `true`, `3` | `pgen/star_vet_ic.cpp` (`StarIcEquil`) |
| `problem/star_ic_equil_last_march`, `star_ic_equil_accel` | The last round ends on an integration and is accepted; the integration holds each cell's radiative acceleration, not the force per volume. | false, false | prod: `true`, `true` | as above |
| `problem/user_srcs`, `user_hist` | The problem generator's source terms (star_vet: the star's gravity) and history columns. | `false`; star_vet with `<rad_vet>` on a fresh start: `true` | all: `true` | `pgen/pgen.cpp`, `pgen/star_wb_defaults.cpp` |
| `rad_vet/opacity` | `const`, `powerlaw`, `user` or `table` (Rosseland and Planck tables named in `<problem>`). | `table` with `problem/star_opac_table`, else `const` | all: `table` | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/kappa_p`, `kappa_e`, `kappa_f`, `kappa_s` | Constant opacities per unit mass: Planck (emission), energy mean (absorption), flux mean, scattering. | 0, = kappa_p, = kappa_p, 0 | not named | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/c_light`, `arad` | Speed of light and radiation constant in code units. The start-up log compares them with the values `<units>` implies. | required | per deck | `rad_vet/rad_vet.cpp` (constructor) |
| `rad_vet/temp_unit_kelvin`, `rho_unit_cgs`, `kappa_unit` | Unit conversions for the table lookup: K per code temperature, g/cm^3 per code density, code opacity per cm^2/g. | 1.0 | per deck | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/coupling`, `gas_feedback` | Gas-radiation exchange on; exchange acts back on the gas. | true | all: `true` | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/force_reference`, `force_reference_work` | well-balanced radiative envelope (`wb_level`): the reference radiative acceleration, the gas receives only the residual force; its work is paid as `split` (required by the scheme): E pays it, in stage 1 at the solve's own time and velocity, in stage 2 the rest of what the gas got in the hydro's two stages, so the sum is exact (at each solve's own time; `false`: the older booking, the gas eint pays the stiff share sigma = 1 - exp(-dt c kappa_P rho (1 + 4 E/eint)) of it, first order in time). `wb_level`: the reference on level sets of Phi_eff, rebuilt each step from the force the solve gave the gas, at the middle of the next step on the line through the last two steps' ends (a restart file holds both; one written before 2026-12-17 starts with its own reference). With it v_r is second order in time on the t9 column (one pair of steps at tau 100 to 1000 gave 1.5, an error of 0.4 cm/s, not explained). In gas thinner than about 1e-11 g/cm^3 near the density floor v_r does not converge smoothly with any reference: 0.2 to 1.3 km/s at steps of 41 to 328 s (`star_small`). Its bins are `wb_level_nbin` bins uniform in Phi_eff on Cartesian meshes and where Phi_eff is not spherical under `wb_dirs = all`, else the x1 shells. `wb_level_nbin` defaults to `<mesh>/nx1` on spherical polar, else nx1/2. A fresh star_vet start without the key takes `wb_level` (cart, sp, cs alike); a restart keeps its stored key. With x1-shell bins and no pgen reference in Phi_wb (rhse) the steady start gives the first reference. `wb_arad` and `wb_arad_md` are removed: a run or restart that names them stops (set `wb_level`). | `none` (star_vet fresh start: `wb_level`); `auto` (= `split` there) | all: `wb_level`, `split` | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/e_floor` | Floor of E (code units). | FLT_MIN (1e-4 on a fresh star_vet start) | all: not named (1e-4 by default) | `rad_vet/grid/rad_vet_geometry.cpp` (constructor) |
| `rad_vet/floorcap_rho`, `floorcap_v` | (also `<mhd>`: the gas energy without \|B\|^2/2.) Floor-gas cap: in cells with rho below `floorcap_rho`, \|v\| is capped at `floorcap_v` in the cell's floor share dfloor/rho (scale 1 - (dfloor/rho)(1 - f): floor gas fully, dense gas not, no density switch) (no cap on T); the removed energy goes to E (momentum is removed and reported). | off | all: `1e-14`, `3e7`; prod: the same, bsg not named | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/floorcap_lz` | The floor-gas velocity cap scales only the momentum without L_z: spherical polar r / theta, Cartesian the part off phi_hat = (-y, x)/R, the cubed sphere the part off phi_hat in the metric of the covariant momentum (`GnomonicPhiHat`, p_phi = m_a phi^a). The phi part is kept, also where it alone exceeds `floorcap_v`, so L_z is exact. (The cap itself measures \|v\| in the metric norm on the cubed sphere.) | true with `floorcap_rho` (recorded; a restart file without it: false) | all: default | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/floorcap_lz_spin` | REMOVED: FATAL if named. The floor-gas cap no longer gives L_z to other gas; with `floorcap_lz = false` the L_z it removes is booked in the L_z ledger. | - | - | `rad_vet/params/rad_vet_params.cpp` (CheckKeys) |
| `rad_vet/advect_face` | The normal velocity that carries E through a face: `mean`: of the two cells; `hydro`: the gas's own, the stage's final mass flux over its donor's reconstructed face density (a first-order LLF face: the mean), so radiation and mass see the same divergence, to O(dt^2) (the slip has the hydro step's stage weights, the cells' velocity the implicit solve's). Under `<mhd>` a face with an HLL flux (hlle, llf, HLLE rows at the poles, HLLD without star states, `cs_lowbeta_fallback`, `fofc_rsolver = hlle`), which also moves a density jump: the velocity of a density without one, (S_R v_L - S_L v_R)/(S_R - S_L); where the jump cancels the mass flux to 1e-8, the cells' mean. Physical boundary faces and the face beta term keep the cells' velocity. Costs 6 cell-sized arrays, 3 of them in the scratch arena where it has room (layered mesh: 1 more, and an exchange of v_1 across the interfaces per stage; cubed sphere: 3 more, and an exchange of v). `<hydro>` llf and hlle take the same HLL velocity; roe, ausmpup, hllc, lhllc and advect the donor's density. Every integrator: the slip is summed with the stages' weights in U^{n+1} (rk4: the final weights of its 2S register). The cubed sphere without its shared seam flux (another `reconstruct` than plm): a seam face's density is the two panels' mean, as its flux is. Without `<hydro>` or `<mhd>`: `mean` (no gas velocity). | `hydro` (`mean` without a fluid) | - | `rad_vet/params/rad_vet_params.cpp`, `rad_vet/solve/rad_vet_imex.cpp` (`FaceSlip`) |
| `rad_vet/advect_light` | The radiation energy that the gas velocity carries through a face: `gas`: the upwind cell's own reconstruction, as its mass and energy (PLM; the donor cell where the gas took the first-order flux; at most twice the donor's value in a mesh end's cell), a lagged correction, the matrix keeps the mean; `mean`: the mean of the two cells, which at a shock thinner than a cell puts the light of the cell ahead into the flux, so that the shock lags and too little light gets out (`flux_breakout`). A run continued from a restart file without the key takes `gas`; name `rad_vet/advect_light=mean` to keep the old flux. | `gas` (`mean` before 2026-12-23) | - | `rad_vet/params/rad_vet_params.cpp`, `rad_vet/solve/rad_vet_faces.hpp` (`CarriedE`, `AdvectLight`) |
| `rad_vet/advect_cross_face` | With `advect_face = hydro`: `true`: the cross advective flux (FaceCross) carries both cells' radiation pressure with the face's one velocity (the FaceMeanL mean of the cells' beta, sloped layer ghosts, plus the slip), as E; `false`: each cell's P with the other cell's velocity (per-cell transport/work closure) | `true` | - | `rad_vet/params/rad_vet_params.cpp`, `rad_vet/matter/rad_vet_momentum.hpp` (`FaceCross`) |
| `rad_vet/face_flux_bound` | What is kept within c E at a face: `branch`: the whole flux of the diffusion branch (memory and gradient together), so that the steady light does not depend on the time step; `memory`: its memory alone, first order in time where the cut acts. Read only when named | `branch` | - | `rad_vet/params/rad_vet_params.cpp`, `rad_vet/solve/rad_vet_solver.cpp` (`FluxCeiling`) |
| `rad_vet/advect_cross_share` | The share of the cross advective flux (FaceCross) at a face: `face`: the face's (1 - w)(1 - theta), as the E part's, so that it relaxes at the rate of the diffusion branch's flux memory; `cell`: the cells' own shares of the step, outside 1 - w, first order in time where 0 < w < 1. Read only when named | `face` | - | `rad_vet/params/rad_vet_params.cpp`, `rad_vet/solve/rad_vet_faces.hpp` (`FaceWeights`) |
| `rad_vet/closure_line_reach` | How many spacings of its two sets the closure line reaches ahead; farther, stage 1 sweeps instead. 2 is the most the time step may grow at once. Read only when named | `2` (1.5 before) | - | `rad_vet/params/rad_vet_params.cpp`, `rad_vet/closure/rad_vet_closure.cpp` (`ClosureExtrap`) |
| `rad_vet/closure_redo_min` | How many times a fresh start's first step is redone with the closure of its own end state whatever the change is; beyond that, until the change is below 1e-3. With `force_reference = wb_level` at least 2 (if not 0): the last redo takes the reference that the redo before it measured. Read only when named | `1` (0 before) | - | `rad_vet/params/rad_vet_params.cpp`, `rad_vet/closure/rad_vet_closure.cpp` (`ClosureRedo`) |
| `rad_vet/face_force` | The thin share of a face's momentum flux, whose difference over a cell is the radiation force: `rays`: it carries the rays' own momentum flux through that face (FaceRayK); `cells`: the half ranges k+- of the rays at the cells' centres alone, which miss the force by tens of per cent in cells that are not thin. Read only when named; `face_surface` keeps `cells` | `rays` (`cells` before) | - | `rad_vet/params/rad_vet_params.cpp`, `rad_vet/solve/rad_vet_faces.hpp` (`FaceRayK`) |
| `rad_vet/vet_gd_wall_flux` | Spherical polar: what a ghost beyond a periodic (or mirror) wall reads where the wall's image turns the directions off the set (every theta wall; a phi wall whose width is no multiple of the set's spacing): `true`: up to 6 directions with weights that keep uniform light and bring the light that leaves by one wall back by the other (exact along the radius, the set's own misfit goes to directions tangential to the shell); `false`: the 3 nearest directions alone, which lose or gain 10 per cent of that light near a star and all of it far from one. Read only when named | `true` (`false` before) | - | `rad_vet/params/rad_vet_params_closure.cpp`, `rad_vet/closure/rays/sc_wall_table.cpp` (`ScWallWeights`), `rad_vet/closure/rays/sc_tables.cpp` (`ScWallFlux`) |
| `rad_vet/closure_w_beta` | The gas velocity in the blend weight w (the rays' flux in the gas's frame): `iterate`: of each Newton pass that remakes the face coefficients; `start`: of the solve's start, first order in time in moving gas where 0 < w < 1. Read only when named | `iterate` | - | `rad_vet/params/rad_vet_params.cpp`, `rad_vet/solve/rad_vet_newton.cpp` (`StageOpacity`) |
| `rad_vet/cs_radial_area` | Cubed sphere: the area of a cell's r faces in the radial part of its div Pi. `cell`: the whole curved area, as on spherical polar; `closed`: the faces' vector area, short by 1 - dxi^2/12 (7.0e-4 of the radiation force at 16 cells a panel edge, 1.8e-4 at 32). Read only when named | `cell` | - | `rad_vet/params/rad_vet_params.cpp`, `rad_vet/solve/rad_vet_flux.cpp` (`HrRow`) |
| `hydro/dfloor`, `pfloor`, `tfloor` | Hydro floors. `hydro/floor_pay = rad_column` pays the internal energy they create from the radiation (needs `hydro/eos = general`). | FLT_MIN | per deck | `eos/eos.cpp`, `hydro/dual_energy.cpp` |
| `hydro/floor_pay_skip`, `mhd/floor_pay_skip` | Pay also the energy that the density floor and the velocity ceiling change. Needs `floor_pay`. | true (general EOS with `<rad_vet>`; a restart whose file lacks it: true with a NOTE) | all: `true` | `hydro/dual_energy.cpp` |
| `hydro/floor_from_ekin` | (hydro only.) General-EOS hydro: the primitive recovery keeps E; the velocity ceiling's kinetic energy becomes heat, and a kinetic-energy-dominated cell below e(rho, tfloor) pays the deficit from its own r and theta kinetic energy where that covers it. The phi momentum (L_z) is never scaled (where the phi part alone exceeds `vceil`, the r / theta part goes to 0 and \|v\| = \|v_phi\| may stay above `vceil`; Cartesian phi_hat = (-y, x)/R); cells it cannot pay take the floors as before (paid by `floor_pay`). Removes r / theta momentum there (booked: `CLEAN FLOORMOM`). FATAL with another EOS or `dual_energy`. | false (recorded); star_vet with `<rad_vet>` on a fresh start: true with `eos = general` and no `dual_energy` (elsewhere not set) | not named (the fresh default) | `eos/eos.cpp` (constructor) |
| `hydro/dfloor_flux_limit` | (also `<mhd>`: the mass flux carries the gas's specific energy only; the field's energy flux and the EMFs stay.) Scale back the outflow of a nearly empty cell so its density stays above the floor (both neighbours see the same flux; a face scaled to zero mass flux keeps only its normal momentum flux, as a closed wall); the cell's momentum but its L_z part is scaled by the same factor, E fixed (the kinetic energy becomes heat); the momentum taken is booked (`p_ledger` flr, the totals at the end of the run), not handed on: the held gas is the floor's and its weight must not press on the star. | true with `<rad_vet>` (adiabatic, uniform mesh) | all: `true` | `hydro/hydro.cpp` |
| `hydro/dfloor_flux_wall` | (hydro only; with `dfloor_flux_limit`.) Where the limiter closes a face, in the share 1 - th of the mass flux that the donor cannot give, the face is a wall for the cell on its other side: its normal momentum flux is that cell's own face pressure (the first-order flux of the state, along x1 the well-balanced walk, against its mirror image), one value for both cells. Off: F_m - F_rho^2/rho_d, which is no pressure where F_rho is the dissipation of FOFC's LLF: above the last free row of a star it was negative (t9l62, the row pushed out at 1.1 g) or too high (bsg, m35zams: it fell at 0.06 - 0.1 g). Mass, energy and the limiter's factor are the same either way. | false (read only when named) | all: `true` | `hydro/dfloor_flux.cpp` (`DflWall`) |
| `hydro/p_ledger_lz` | (hydro only; 3-D spherical polar with `<rad_vet>`, else FATAL.) `p_ledger` with L_z: per accepted step the change of gas + radiation L_z (`Lz_tot` less the L_z ledger), summed exactly, booked by the same classes (`hflx` the gas torque through the physical x1 faces, am_bflx; cut, fwb and the reference force stay in `rad`), plus the L_z ledger's growth `lzb` and `rbt`, the radiation's torque through the physical x1 faces (booked alike outside the ledger, the history's `Lz_rflx`); prints `CLEAN LZLEDGER`, `user.hst` `LzL_*` in place of `Pr_*`. Reads the state only (bitwise the run without it); two exact L_z sums per mark. The step end's gas and radiation L_z (`<hydro>/p_ledger_lz0`, the restarted first step's base, read before the clean arrays exist) go to the restart file, so the ledger restarts bitwise (`rbt` from `<rad_vet>/lz_ledger_rbt`, which every 3-D spherical-polar run keeps); a file without it does not book the first step. | false (read only when named) | not named | `utils/p_ledger.hpp`, `rad_vet/io/rad_vet_ledger.cpp` |
| `hydro/p_ledger` | (hydro only.) The momentum ledger: per accepted step the change of gas + radiation momentum (Cartesian p_x, p_y, p_z on a Cartesian mesh, the radial p_r on spherical polar and cubed sphere), summed exactly, booked by operator class (boundary fluxes `hflx`, non-telescoping flux divergence `ntel`, sources `src` with the reference force the radiation withholds, radiation update `rad`: its boundary stress and geometric terms, the cone cut the gas does not take `cut`, the unprojected fwb residual `fwb`, floors and the floor-gas cap `flr`, the merged lateral cells `mrg`, the rest `gap`; the start-up is not booked); prints `CLEAN PLEDGER` and adds the `P*_` columns to `user.hst` (star_vet, `am_hist`). Reads the state only (bitwise the run without it); about 10 exact mesh sums per stage. The withheld slopes go to the restart file (`p_ledger_k1`), so the ledger restarts bitwise; a file without them: a NOTE. | false (read only when named) | not named | `utils/p_ledger.hpp`, `hydro/hydro.cpp` (constructor) |
| `hydro/fofc`, `fofc_retest` | First-order flux correction: a trial update from the fluxes flags every cell where a floor or the velocity ceiling would act, and its faces take the first-order LLF flux (both neighbours see the same flux: E, mass, momentum and L_z exact). `fofc_retest` re-tests the flagged cells with the metric-correct internal energy (needs `eos = general`). Needs `nghost >= 3` with `plm`. The cell-stages replaced are counted (`FOFC first-order cell-stages`, the run total). `mhd/fofc` takes the same default (no `fofc_retest`). | true / true with `<rad_vet>` (`nghost >= 3`, no refinement; `fofc_retest` on `<hydro>`; a restart whose file lacks them: true with a NOTE), else false / false | all: `true` / `true` | `hydro/hydro_fofc.cpp` |
| `hydro/fofc_flag_exchange`, `mhd/fofc_flag_exchange` | Every mesh with more than one MeshBlock (cubed sphere: per panel) and a periodic wrap of spherical polar, no refinement, no shearing box: the FOFC flags of the face ghosts (block edge, periodic wrap) are the owner's, so the two sides of a face carry the same replaced flux (mass and energy exact) (one exchange per stage), so the answer does not depend on the MeshBlock layout where a panel seam meets a MeshBlock edge. | true, also on a restart whose file lacks it (a NOTE in the log; name `fofc_flag_exchange=false` to keep the old) | - | `hydro/hydro_fofc.cpp` |
| `mhd/wrap_check` | Spherical polar, theta-periodic, one MeshBlock along x2 (diagnostic): print `MHD WRAPCHECK` lines, the largest difference of the wrap's two sides' x2 fluxes and face EMFs (test `mhd_wrap`); FATAL otherwise. | false (read only when named) | not named | `mhd/mhd.cpp`, `mhd/mhd_fluxes.cpp` |
| `mhd/cs_seam_emf_exchange` | Cubed sphere, GS07 corner EMF (`emf_scheme = gs07`, the only one with `fofc`), more than one MeshBlock per panel: the upwind sides of the corner EMF read the shared seam mass flux in the same-panel ghost rows too (one exchange per stage), so the answer does not depend on the MeshBlock layout (round-off instead of 1e-6 ... 2e-3); conservation and div B are exact either way. | true (a restart file without it: true, with the NOTE) | - | `mhd/mhd_cs_seam.cpp` |

## Layout and reproducibility

| key | meaning | default | production | read in |
|---|---|---|---|---|
| `mesh/layout_invariant` | Global and shell sums in exact, order-independent form: results independent of the MPI rank count. | true | all: `true` | `mesh/mesh.cpp` (constructor) |
| `mesh/layout_invariant_mode` | `tile`: fixed N x N lateral tiles as the summation and multigrid units, so results depend neither on the rank count nor on the layout of whole-tile MeshBlocks (with ray walls in theta: one MeshBlock along x2); `exact`: every cell term exact (about +8 % cost). `block` (older files) is read as `tile`: the same sums. | `tile` | `tile` | `mesh/mesh.cpp` (constructor) |
| `rad_vet/vet_gd_band_ring` | Lend the band intensities per shell from a few slabs: same results, less GPU memory (RUN.md section 6). Naming it true on the cubed sphere with several MeshBlocks along x1 is FATAL (no compact lists there). | on where it applies | A100 sp wedges: `true` | `rad_vet/params/rad_vet_params_closure.cpp` (constructor) |
| `rad_vet/vet_gd_halo_ipc` | Same-node ray halo exchange through CUDA/HIP IPC instead of MPI (off-node partners always take MPI); results are the same either way. `false` saves the IPC buffers: with `time/dt_retry_host = true` it fits the layered AC64 deck on 2 x A100-40 instead of 4 (bitwise to 4 GPUs, ~1.4 GB headroom; the two keys cost ~2.8 % at 4 GPUs). | `false` | not named | `rad_vet/params/rad_vet_params_closure.cpp` (constructor) |
| `time/dt_retry_host` | The dt_retry clones in pinned host memory (`true`; `m1`: the radiation's clones only) instead of on the GPU: the same bytes are restored, so results are bitwise. Use it to fit a deck on fewer GPUs. The copies run in pieces behind the kernels. | `false` (read only when named) | prod: `false` | `driver/dt_retry.cpp` |
| `rad_vet/rays_td_old` | Where the older of the two kept ray sets lives: `device`, or `host` (a pinned host copy; one ray array less on the GPU). Results are bitwise the same (SCHEME.md, section 5). | `device` (read only when named) | prod: `device` | `rad_vet/params/rad_vet_params_closure.cpp` (`ReadClosureKeys`) |
| `mesh/layout_tile` | Tile size N for `tile` mode. N dividing `<meshblock>` nx2 and nx3 (FATAL otherwise); a tile smaller than the MeshBlock needs one MeshBlock along x1 or `layout_tile_x1` (rad_vet). Recorded. Without it (restart of an older file) the MeshBlock is the tile. | fresh start: `16`, so every layout of whole 16 x 16 tiles gives the same answer without naming it; the square lateral MeshBlock where such tiles do not fit (lateral size not a multiple of 16, more than one MeshBlock along x1, SMR/AMR, an odd number of MeshBlocks on a periodic line) | `128` | `mesh/mesh.cpp` (constructor) |
| `mesh/layout_tile_x1` | x1 length L of the tiles (`tile` mode): the mg x1 lines (block-Jacobi at the segment ends), the E floor's radial column and the sums (VetLayReduce, HistSums) work on x1 segments of L cells, so every split along x1 into whole segments gives the same answer (bitwise). L divides `<meshblock>` nx1. Recorded (in the rst). With more than one MeshBlock along x1 it must be named (rad_vet FATAL otherwise; `0` accepts a split-dependent answer). | unset: the MeshBlock's x1 extent | `32` | `mesh/mesh.cpp` (constructor), `rad_vet_params.cpp` |
| `mesh/layer_f`, `layer_x1` | Layered mesh: x1 layers of MeshBlocks, each with its own uniform lateral resolution. `layer_f` = f_0:f_1:... is each layer's lateral coarsening from x1min up (powers of 2, neighbours differ by at most 2, the finest 1); `layer_x1` the interfaces (one fewer; lists separated by `:` or `,`), on MeshBlock x1 edges unless `layer_rows` is named. Not multilevel: every MeshBlock has the same cells; the coarse-fine faces are x1 faces, their fluxes the sums of the fine faces (mass, energy, radial momentum and L_z exact). Hydro, MHD and `<rad_vet>` on Cartesian, spherical-polar and cubed-sphere meshes; FATAL on a 1-D mesh and with refinement, `<radiation>`, `<hydro>` with `<mhd>`, particles, self-gravity, `merge_lat`, the shearing box and the implicit transverse conduction. Recorded. SCHEME.md, section 3. | unset (uniform mesh) | prod: bsg `2:1:2`, `2.43495e12:3.82635e12` | `mesh/mesh_layers.cpp` (`Mesh::LayerSetup`) |
| `mesh/layer_f1` | x1 coarsening of each layer (one per layer, powers of 2, the finest 1, neighbours 2:1, in any combination with the lateral step). An x1 ghost across a 2:1 x1 interface is the other layer's own cell with its true geometry (spherical polar, cubed sphere, Cartesian). Excludes `layer_rows`. | all 1 | not named | `mesh/mesh_layers.cpp` |
| `mesh/layer_rows` | k_0:k_1:...: layer l is k_l MeshBlock rows of `<meshblock>` nx1 cells over its own x1 extent, so the interfaces (`layer_x1`) sit anywhere and the layers' x1 spacings may differ by any ratio. The counts sum to `<mesh>/nx1` / `<meshblock>/nx1`. | unset | prod: bsg `1:2:2` | `mesh/mesh_layers.cpp` |
| `mesh/layer_order` | MeshBlock order of a layered mesh: `row` (row by row along x1) or `column` (each rank's MeshBlocks span every row of its lateral columns). A restart keeps the file's order (a different one is FATAL). | `row` | prod: bsg `column` | `mesh/mesh_layers.cpp` |
| `mesh/x1_head_n`, `x1_head_d` | Attached cells: `x1_head_n` cells of total depth `x1_head_d` (code units) below `x1min`, their widths in a constant ratio; every face at and above `x1min` is unchanged. `nx1` = the old cells + `x1_head_n`. Spherical polar and cubed sphere; with layers it is the first layer (`layer_rows = 1:...`, `x1_head_n` = `<meshblock>/nx1`). FATAL with `f_stretch_r_head*`, `_tail*`. SCHEME.md, section 4. | off | prod: t9l62 `23`, `5.56e11`; m35mms `44`, `2.23e11`; m35zams `40`, `4.0e10` | `mesh/mesh.cpp` (constructor) |
| `mesh/nghost` | Ghost cells; `<rad_vet>` needs >= 2, `fofc` with `plm` >= 3. | 3 on a fresh VET run | all: `3` | `mesh/mesh.cpp` (constructor) |
| `meshblock/nx1`, `nx2`, `nx3` | MeshBlock size. Spherical polar (wedges and the full sphere) and the cubed sphere take several MeshBlocks along x1 (the ray sweep level by level, bitwise the sweep of one MeshBlock, also with the ray cut); in tile mode they need `layout_tile_x1` (FATAL otherwise; `0` accepts a solve that differs at its tolerance). `star_vet` on a wedge takes several MeshBlocks along x1 (its radial column is the global one; with `layout_tile_x1` bitwise to one MeshBlock). | = mesh | per deck | `mesh/mesh.cpp` (constructor) |
| `mesh/use_grid_stretch_r` + `f_stretch_r`, `mesh/use_grid_stretch_r_poly` + `f_stretch_r_c*` | The x1 stretch (exponential, or the polynomial map with its bumps / plateaus / head / tail): the radius on spherical polar and the cubed sphere, x1 on a Cartesian mesh (`Mesh::cart_str1`: the metric arrays of `Coordinates::CoordCartesianStretch`, faces from the global index, periodic x1 ghosts wrapped; hydro, `<mhd>` (CT with edge lengths), rad_vet and the ray slab read them). Cartesian: FATAL with `<radiation>`, `<gravity>`, refinement, isotropic viscosity / conduction, Ohmic / ambipolar diffusion, `rad_vet/floorcap_lz` and a problem generator that sets uniform x1 positions (`ProblemGenerator::x1_stretch_ok`). Recorded. | false | sp / cs stars per deck | `mesh/mesh.cpp` (constructor) |

Changing the mode changes the round-off of the sums: switch at a fresh start, or accept a
round-off change at the restart.

## Output and verbosity

| key | meaning | default | production | read in |
|---|---|---|---|---|
| `rad_vet/verbose` | 0: the `CLEAN cycle` lines, `CLEAN WARNING` lines and event lines (`CLEAN WORST`, `GNSW`); 1: also the per-solve diagnostics (`CLEAN MCAP`, `OLDVEC`, `LZ`/`LZB`, `WBFCT`, the `XT` write-back closure, the ray cut, the `HRFLUX books`, `thin share`, `face_f` lines); 2: also a `CLEAN PASS` line per pass of every solve (Krylov its, the changes de / dv, the tolerance they are tested against, the round-off levels fe / fv, `clos` / `opac` where the pass took a closure / opacity refresh) and, with `ray_foot = overlap`, the sweeps' light balance (`CLEAN FOOT`). `CLEAN WARNING` lines always print. | 0 (read only when named) | all: `1` | `rad_vet/params/rad_vet_params.cpp` (constructor) |
| `rad_vet/floorcap_report` | With `floorcap_rho`: print the cumulative floor-gas cap counters every N cycles (0 = never). | 25 (read only when named) | all: default | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `<outputN>/compress` | (`file_type = bin`, `rst`.) Write packed files, without loss (RUN.md, Size of the restart and snapshot files). | false (read only when named) | prod: restart files of all four stars and t9l62's snapshots `true` | `outputs/outputs.cpp` |
| `<outputN>/round_bits`, `round_exact` | (`file_type = bin` only; FATAL for `rst`.) Keep this many of a float's 23 mantissa bits in the file; the variables in `round_exact` stay exact. Lossy in the file only, never in the state. | off, `dens,eint` (read only when named) | prod: t9l62 `14`, default | `outputs/outputs.cpp` |
| `<outputN>/file_type = grid` | The grid points of every MeshBlock (OUTPUTS.md 2.1), written at the start, after each restart and after a refinement that changes the mesh; no `dt` / `variable`. Keys `cartesian` (the (x, y, z) of the centres; default true on spherical polar and cubed sphere, false on Cartesian meshes), `ghost_zones` (those also of the ghost cells; default false), `id` (default `grid`). | not written | not named | `outputs/outputs.cpp`, `outputs/grid.cpp` |
| `time/ndiag` | Print the cycle line every N cycles. | 1 | all: `50` | `driver/driver.cpp` |
| `hydro/floor_audit` | Print the floor events and their payment every N cycles (`floor_audit cycle` lines). Needs `eos = general`. | 0 | all: `1` | `hydro/dual_energy.cpp` |
| `hydro/floor_audit_worst` | With each `floor_audit` report, every rank prints its cell of the largest energy the inversion created ((E_after - E_before) x vol): its place and its density, total / internal energy, kinetic energy by component and potential before and after (`floor_audit_worst` lines). No effect on the state. Needs `floor_audit`. | false (read only when named) | not named (diagnosis) | `hydro/dual_energy.cpp` |
| `time/nan_check_cycles` | Check the state for NaN every N cycles and stop if found (0 = off). | 100 | all: `100` | `driver/driver.cpp` |

## Removed keys

The removed `<rad_vet>`, `<time>`, `<hydro>`, `<mhd>`, `<mesh>` and `<problem>` keys are
one table, `CheckKeys` in
`rad_vet/params/rad_vet_params.cpp` (exact names and `name*` prefixes, e.g. `clean_*`,
`time2_*`, `hrflux*`, `csc*`, `vet_col_*`, the `implicit_*` keys the code does not read).
**A removed key named in a deck, on the command line or stored in a restart file stops the
run (FATAL).** Restart files of older codes are not supported; a file without the `<rad_vet>` clean block, or with another layout
version than `kVetRstVersion` (11), stops the run too. Until the production decks are fixed,
the table accepts the one value they name, with no effect: `ring = off`,
`vet_rotate_avg_ema = 0`, `transport = implicit`,
`closure = sc`, `rst_version = 1`, `lz_return = none`, `newton_conv = budget`,
`clean_stag_kpat`, `clean_stag_fwb`, `clean_stag_fwb_ring = false`, `cs_cross_mono = true`,
`report_newton_fb = false`, `time2_pred_cap = 0.5`, `time2_stage_local_be = false`,
`time2_start = be`, `time2_vstage = true`, `vet_col_lat_taucut = 30`,
`vet_gd_symref = none`, `vet_gd_twin = false` (and its `_det`, `_fuse`, `_lowmem`, `_state`,
`_weight` at the decks' values), `<time>/dt_retry_fac_t2 = 0.9`, `dt_retry_t2_be = 0`. The
removed study keys are accepted at their old default value (no effect)
and stop the run at any other value; the table lists them.

The ray cleanup of 12-19 (one scheme, ray_jiang_lean, and one fallback, ray_book_local)
removed, with no accepted value: `ray_jiang`, `ray_jiang_ang`, `_cell_mu`, `_foot`, `_lb`,
`_lin` (the old Jiang path); `ray_local_chord`, `_direct`, `_edge`, `_halo`, `_layout`,
`_lb`, `_ringwin`, `_turned`, `_turned_list`; `ray_book_exact`, `_foot`, `_foot_source`,
`_net`, `_hybrid`, `_order`, `_geo`, `_wall`, `_wall_scale`, `_face_stress`;
`ray_book_local_cshare`, `_diag`, `_fuse`, `_kf`, `_lbc`, `_lbw`, `_vfcache`, `_blend`;
`ray_source`, `face_rays_thin`, `face_thick_depth`, `cell_hole_fill`,
`closure_fsc_persist`, `problem/star_top_diag_rmin`, `_rmax`.  It kept one value of
(named with it: accepted): `ray_local_order = 2`, `ray_local_map = k`,
`ray_local_cons_t3 = 2`, `ray_book_rest = true`, `ray_book_srcw = true`,
`ray_book_vd = 2`, `ray_book_jc = 2`, `ray_book_local_table = true`,
`ray_book_local_split = true`, `ray_book_local_way = true`, `ray_book_local_lb = 4`,
`moving_order2 = true`, `closure_builds = 1`, `closure_one = late`,
`closure_line_reach = 2`, `closure_line_scope = 2`, `closure_w_beta = iterate`,
`face_force = rays`, `face_flux_bound = branch`, `face_flux_share = flux`,
`advect_cross_face = true`, `advect_cross_share = face`, `cs_radial_area = cell`,
`newton_dm_start = slope`, `newton_first_norm = budget`, `vet_gd_wall_flux = true`,
`ray_walk = false` (the four production decks name it), `ray_jiang_lean_mu = 1`,
`ray_jiang_lean_g = true`, `ray_jiang_lean_lb = 1`.  A restart file that stores one
of these at the old default prints a warning and runs.

Removed keys whose value follows from the run (`recipe::Rule`; FATAL when named or stored
otherwise):

| key | the rule |
|---|---|
| `time_scheme` | `sdirk2` (every mesh, polar boundaries too); `be` with an integrator other than rk2 |

The star_vet options that no deck or test used were removed the same way: one table in `pgen/star_vet.cpp` (`kRemoved`). `(none)`: any
named value is FATAL. The closed inner wall, its zero face fluxes (`StarWallFlux`) and the
WB window of the gravity source are always on; the sponge runs the Lawson form (a restart
file with a sponge and without `star_sponge_form`: FATAL).

| removed `<problem>` key = value | | |
|---|---|---|
| `star_gravity` = `wb` | `star_bc_inner` = `wall` | `star_bc_inner_table` = (none) |
| `star_wall_closed` = `true` | `star_wall_zero_flux` = `true` | `star_wb_grav_window` = `true` |
| `star_bc_linhao` = `false` | `star_gm_table` = (none) | `star_drive_t0` = `0` |
| `star_drive_closure_lin` = `const` | `star_ic_remap_file` = (none) | `star_ic_rad_thin` = `false` |
| `star_esrc_const` = `0` | `star_esrc_rmax` = (none) | `mlt_closure_dout` = `0` |
| `star_sponge_form` = `lawson` | `star_seed_k` = `4` | `star_seed_kdist` = `box` |
| `star_seed_ylm` = `false` | `strip_bg_on_restart` = `false` | `strip_bg_time`, `_tau`, `_rho_fac`, `_rho_max` = (none) |
| `eos_reinit_from_t` = `false` | `eos_reinit_done`, `_done_cycle` = (none) | |

Removed values: `mlt_closure = pressure` (`frozen` | `adaptive`); with `star_seed_band = old`
a seed needs `star_seed_nk > 0` (the single-mode seed was removed).

## Appendix: advanced and internal keys

These keys hold the scheme (the templates run the defaults) or are solver
internals. Do not change them without a dedicated test (energy and momentum conservation, a
bitwise restart check, and a comparison with the templates).

Scheme options (in brackets the templates' values):

- Removed: one scheme, no options. A deck
  or restart file naming any of these stops the run (`CheckKeys` "-" rows): `face_closure`
  (trunk), `nda_wcone`, `nda_one`, `face_average`
  (depth: the x1 face opacity, D E at every face and the rays' lateral flux by optical
  depth), `face_opacity_x1`, `face_pressure_lat`, `ray_foot` (overlap), `ray_foot_layers`
  (finest), `vet_bc_diff` (face), `vet_bc_bath` (true), `flux_balance_lat` (true on the
  cubed sphere), `closure_c1_line` (true), `face_xdonor_freeze` (0), `update_floor_diag`,
  `dbg_nan`.
- Removed value: `vet_gd_theta_wall` = `extrap` (zero-gradient theta
  ghosts; no deck or test used it); the values are `periodic`, `mirror` (the default on a
  reflecting theta wall) and `vacuum`.
- Removed: `lz_return` (none: named
  `none` runs, `ring` / `star` stop the run). No L_z goes back to the gas as a rotation of
  the whole star or to the rings: flux_cone's cut L_z, of the cells' F rows
  and of the stored state (`FluxConeState`) alike, and the thin share's are booked in the
  L_z ledger (`LzBook`).

- `closure_w_c0` (0.3), `closure_w_c1` (0.6): thresholds of the weight of the kinetic share.
- `face_surface` (false, read only when named): an opaque cell shines into thin gas beside it from its surface, not from its centre, in the energy flux and in the pressure at the face (SCHEME.md). Every geometry, also with `layer_f`. Test `face_surface`.
- `face_donor_both` (false, read only when named): the share of the rays' own sum in a face's flux takes both cells as donors, each by its half range of directions, so the flux doesn't jump where it changes sign. Only with `face_surface = true`, else FATAL; meant to be used together with it.
- `face_in` (false, read only when named; `true` in the four production decks; SCHEME.md, Moving media; all geometries; carried by restart files; a restart may switch it on or off; second order in time: test order_face_in): the half range a thin cell sends into a thick neighbour is taken at their face instead of at the thin cell's centre. A ray that entered the thin cell through a side it shares with another thick cell carries that cell's source S (RayFaceIn, rad_vet_closure_faces.cpp); no effect in a laterally uniform medium. Opaque 3-D spheres: total E 1.105 -> 1.002 and 1.129 -> 1.026 of exact.
- `ray_book` (false, read only when named; not in the production decks): every ray's light booked in the cells and through the faces it crosses, so that E = J is the steady solution of the E rows; half ranges above 1 are a known flux (the rest) and the books' source enters the E rows at the faces' weight. `face_in` is off with it. On a curved mesh only with `ray_local` and `ray_book_local` (the fallback scheme, [RAY_BOOK.md](RAY_BOOK.md)); on a Cartesian slab the slab's books.
- `ray_slope` (false, read only when named; `true` in the four production decks; spherical polar and the cubed sphere, on a Cartesian mesh only the first of its two parts; a restart may switch it): a stellar surface on cells of about one optical depth. (1) Where a ray goes from a cell to a thinner or thicker one, the thicker, hotter cell keeps its own slope of the source S up to their face, not S itself (which made light wherever the optical depth per cell varies); an isothermal opaque cell still shines with its S. (2) An x1 face takes the rays' energy and momentum flux from the light at the face (each direction carried there from the cells' centres, RayCarry, rad_vet_closure_faces.cpp), not from an interpolation between the centres' fluxes. Both are exact for S linear in optical depth at any cell depth (SCHEME.md). Test `star_face_light`.
- `ray_gas_root` (false, read only when named; every geometry, merged lateral groups included; holds no state, a restart may switch it): the thermal source of the rays' sweep takes the T that balances the stage's gas row at the sweep's own E, F and opacities (SCHEME.md). Without it the source takes the T of the Newton iterate, whose remainder where kappa_P >> chi is a false source: an evolved t9's photosphere swung from step to step, and S fell to <= 0 in some cells (`ray S` in `CLEAN CLAMP`). No effect without gas feedback, in the steady start and with rays built from the old state.
- `closure_ray_min` (1e-3): the centre of the rays' share s of the closure, a C1 smoothstep in log10(J/(closure_ray_min E)) over [-1, 1] (s = 0 at J <= 0.1 closure_ray_min E: the fill's closure; 1 at J >= 10 closure_ray_min E: the rays'); ClosureFill blends s (rays) + (1 - s) (fill), neighbours weighted by their s. (A hard switch would flip near-vacuum cells from pass to pass.) 0 (rays' closure wherever J > 0) fails idort_beams (flux_err .085). FaceBracket's donor-J floor in ray holes, min(1e-3 E_old, R), is fixed (continuous).
The ray foot (no key): the intensity with which a ray enters a cell is the mean over the part of the upwind shell that the cell covers as seen along the ray, from a table made once (`rays/sc_overlap.cpp`): each cell's light goes on whole, so light is kept per shell and direction to round-off, except on the first shell of the outward sweep, which keeps `corners`, and across the wedge's walls, where the directions are mapped. The cells' limited slopes are part of the mean. Any increasing radii: the tables are made at the mesh's own ratios of neighbouring radii if these are few (logarithmic shells: one table), else at steps of 0.15 cells (0.25 if no two shells are closer than 0.45 cells) with the straight line in the ratio's square between two tables, which keeps the light and the weights >= 0 exactly; the start prints their number and size. At every build each donor cell must be read in full (to 1e-12 of its own area, the slopes' moments to 1e-13 of a cell), counting the readers that a mesh without walls would have beyond them; else the run stops (a wedge with a wall about 20 degrees or less from a pole can stop too, seen where its phi cells do not divide the full circle; cause not known yet). The tables are made on the device, the mesh's sines and cosines on the host in extended precision (x86: 80 bit, ARM: 128 bit), so x86 and ARM builds differ in the last digits and a restart on the other machine is not bitwise. Making them needs more device memory than they take (A100: 4.4 GiB for t9l62's 1.9 GiB; 10.7 GiB for 5.4 GiB on a part of bsg's shells). On x1 layers (wedges only) the tables' steps are in each layer's own cells, and each 2:1 interface has a table of its own between the coarse and the fine cells. A run stops with "too many donors" from 2^30 band cells x directions on a rank (a column of blocks counts once; on layers once more next to a coarser layer, four times more next to a finer one; on a mesh with three widths every column of the middle width counts six times). With MPI it also stops if blocks x band cells x directions on a rank reach 2^31. It needs fixed directions; on spherical polar also a 3-D wedge or the whole sphere and `layout_invariant`; on the cubed sphere (`rays/sc_cs_overlap.cpp`) one MeshBlock along x1. Any other run stops with an error. On a Cartesian mesh, where the cells tile the plane already, `overlap` scales a cell's two slopes together, so that no intensity becomes negative, and keeps the light next to an open side wall (`rays/sc_foot.hpp`). On the whole spherical-polar sphere the band of neighbour cells is half a ring deep (a cell at a pole reads all around it), which takes memory: few large MeshBlocks per GPU are best. A lateral read clamped to the band stops the run. `verbose` >= 2 prints the light balance of every sweep (`CLEAN FOOT`).
- `ray_cut_r` (0.003, in (0, 1]; used with `ray_cut_err = 0` only): the accepted reach R = |grad S|/(chi S) of the diffusion limit: the part of a shell's light that is not the rays' is at most (ray_cut_r/R)^2 (SCHEME.md, where the rays start), the closure error left in at most of the order of its square. 0.01 before 2026-11-26: a restart file that holds 0.01 keeps it, with a NOTE (name `ray_cut_r=0.003` to switch); one without the key takes 0.003, with a NOTE.
- `ray_cut_err` (0; every geometry with a ray cut, through one function, `RayShares`; every kind of rays; carried by restart files, a restart may name it): > 0: the ray cut from the diffusion limit's error in K/J, rms over a shell (from the slope and curvature of S and the gas' velocity, SCHEME.md, where the rays start): the shares of the rays keep a shell's rms error near this value (1e-4: a fifth of the tracks' own error in thick cells). It bounds the shell's rms where the rays start, from an expansion to second order, not every cell and not to the last digit: a light pulse with v/c = .04 (`order_space_mid`) keeps 7e-5 rms over all shells and 1.3e-4 in the worst one; of an evolved t9's cells near the cut a fifth has a larger error than the formula's. 0: the cut from the largest R of a shell (`ray_cut_r`, `ray_cut_thick`), which one evacuated plume cell can hold down. Known fault: with 1e-4 the RSG column of the test `order_star_column_cs` bursts at its full time step, because the closure's line in time goes too far past the last sweep in the cells that now take the diffusion limit; the limited line (`closure_line_limit`, not in this branch) removes it. So do not name it for an RSG without that.
- `ray_cut_pad` (16), `ray_cut_thick` (20): the TD ray arrays' margin below the cut, and the thick cells' exemption (a cell's R counts times 1 - chi dr/ray_cut_thick, 0 from there on). Removed: `ray_cut_wait`, `ray_cut_step` (the shares follow the state in every sweep).

Solver internals (in brackets the templates' values): `newton_conv_max`
(1e-9; a restart file keeps its own value),
`newton_dv_tol` (1e-7; 0 = the old test: the velocity test |dv|/v_max of the
passes at max(the budget's tolerance, this value)), `solver_tol`, `newton_tol`, `solver_maxit` (200), `newton_maxit` (200),
`solver_mg_levels` (default 2, the levels of the
multigrid preconditioner), `solver_mg_operator` (read only when named; true:
the preconditioner's residual on the mesh takes the whole operator, across
MeshBlock and tile edges, at one more ghost exchange per V-cycle; the solution is the same to
the solver's tolerance),
`time/dt_retry_views`, `time/dt_retry_host`, `time/restart_refill_ghosts`
(false: restarts are bitwise).

Tests and diagnostics: `dbg_inf`.
State kept in restart files: `ray_cut_now` (the first swept shell),
`ray_cut_floor` (only with `mesh/x1_head_*`: the shell below which the
rays have no band or tables, the head's cells + `ray_cut_pad`).

Removed keys stop the run ([Removed keys](#removed-keys)).

Keys that are never read are listed by the `never read` warning after the first cycle.
