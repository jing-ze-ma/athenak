# Input keys of the VET radiation scheme

This page lists the keys a user sets for a run: the scheme, the rays, the time step, the
boundaries, opacities and units, the layout mode, and output. The production values are those
of the star templates in `inputs/stars/` (`star_bsg`, `star_m35mms`, `star_t9l62`:
3-D spherical-polar wedges, one MeshBlock along x1, fixed rays, problem generator
`star_vet`). Solver internals and keys without effect are listed only by name in the
appendix. A full sphere with poles or a stretched theta under the rays are in the
code but no deck or test covers them ([SCHEME.md](SCHEME.md), "In the code but not tested").

Columns: **default** is the value the code uses when the key is absent; **production** is
the value in the templates (`all:` when the three agree); **read in** is the file and
function that read the key (paths relative to `src/`).

Many defaults differ between a **fresh start** and a **restart** whose file does not hold
the key (the restart default keeps an old run unchanged). The start-up log prints every default
it applied together with the reason, e.g. `(default with vet_gd on a fresh start)`. A fresh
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
stored in the restart file, not the code default.** When a `-i` deck is given, each such key whose stored value differs from the code default prints one `CLEAN WARNING restart: block/key = value from the restart file (code default d; the deck does not name it)` after the first cycle; the value is still used (name the key in the deck to choose; a restart without `-i` prints none). If the file does not hold the key either,
a key that corrects the scheme takes the fresh default, with a `### NOTE: ... the fix applies`
(name the old value to keep the old behaviour), and a stored old value of `merge_lat_mom`,
`merge_lat_blockend`, `fofc_flag_exchange`, `flux_balance_lat` or `mlt_src_time` prints a `### NOTE` with the name to switch; the other keys take their restart default. For a
file of an older scheme use `restart_old_files.txt` (below).

Example: a restart file had stored `solver_maxit = 800` from an earlier deck. The fresh default
is 200, but the restart runs with 800 when the new deck does not name the key.

Rules:

- The decks name only what differs from the default, so `-i <deck>` does not replace the
  other stored values: name on the command line each key a file stores differently. For a
  file of older code see below. The grid keys
  (`<mesh>` x1min..x3max, nx1..nx3, nghost, the stretch keys and `<meshblock>` nx1..nx3)
  must stay as the file was written: a change is FATAL.
- `athena -r <file>.rst -i <deck> -n` prints the merged parameter list and quits (keys the
  modules add later are not shown).
- After the first cycle the code prints `### WARNING: N input parameter(s) were never read by
  the code`: a key there is a typo or a key this build does not have.

- The `<rad_vet>` keys `clean_*` lost "clean" (one method is left): the old names in a deck,
  on the command line or in a restart file are read as the new ones with one `### NOTE`; a
  source that names both spellings of a key with different values is FATAL. A restart file of
  this code stores the new names. Removed keys keep their old names (below). Log tags
  (`CLEAN cycle`, `CLEAN WARNING`, `clean_init steady pass`) are unchanged.

| old | new | old | new | old | new |
|---|---|---|---|---|---|
| `clean_bud_maxnorm` | `newton_maxnorm` | `clean_clos1_budget` | `newton_closure_budget` | `clean_closure` | `closure_form` |
| `clean_consistency` | `closure_consistency` | `clean_conv` | `newton_conv` | `clean_conv_kappa` | `newton_conv_kappa` |
| `clean_conv_max` | `newton_conv_max` | `clean_cs_lat_wb` | `flux_balance_lat` | `clean_cs_lz_k1` | `lz_cs_k1` |
| `clean_cs_lz_ledger` | `lz_cs_ledger` | `clean_cs_lz_tel` | `lz_telescope` | `clean_dbg_inf` | `dbg_inf` |
| `clean_init` | `steady_init` | `clean_init_dtfac` | `steady_dtfac` | `clean_init_n` | `steady_n` |
| `clean_init_tol` | `steady_tol` | `clean_lz_ledger` | `lz_ledger` | `clean_lz_ledger_k1` | `lz_ledger_k1` |
| `clean_lz_spin` | `lz_spin` | `clean_maxit` | `solver_maxit` | `clean_maxnl` | `newton_maxit` |
| `clean_pc_sweep` | `solver_sweep` | `clean_ray_cut_count` | `ray_cut_count` | `clean_ray_cut_now` | `ray_cut_now` |
| `clean_ray_cut_r` | `ray_cut_r` | `clean_ray_cut_wait` | `ray_cut_wait` | `clean_ray_min` | `closure_ray_min` |
| `clean_rot_fuse` | `ring_fuse` | `clean_rot_ring` | `ring` | `clean_sp_lz_bnd` | `lz_sp_bnd` |
| `clean_sp_lz_bnd_k1` | `lz_sp_bnd_k1` | `clean_sphere_radius` | `closure_sphere_radius` | `clean_stag_fcone` | `flux_cone` |
| `clean_stag_fcone_emax` | `flux_cone_emax` | `clean_stag_fcone_lz` | `flux_cone_lz` | `clean_stag_mg_levels` | `solver_mg_levels` |
| `clean_stag_opac_passes` | `gas_opac_passes` | `clean_stag_thinf` | `face_thin` | `clean_stag_xdonor_freeze` | `face_xdonor_freeze` |
| `clean_tol` | `solver_tol` | `clean_tol_nl` | `newton_tol` | `clean_verbose` | `verbose` |
| `clean_w_c0` | `closure_w_c0` | `clean_w_c1` | `closure_w_c1` | `clean_wb_exch_local` | `update_exchange_local` |
| `clean_wb_floor_diag` | `update_floor_diag` | `clean_wb_mcap` | `update_mcap` | `clean_stag_fcone_gas` | `flux_cone_gas` |
| `clean_stag_fwb_line` | `fwb_line` |  |  |  |  |

- The star keys `<problem>/star_*` were named `he_*` (one: `hs_*`) in earlier versions. Old
  names in a deck, on the command line or in a restart file are read as `star_*` with one `### NOTE`; a deck
  that names both spellings of a key with different values is FATAL.
  `tools/rename_star_keys.sh FILE ...` renames the keys in decks and scripts. The problem
  generator `-D PROBLEM=star_vet` was `he_star_vet`; CMake accepts the old name.

### Restart files of older code

Files of the old implicit solver, or of early versions of this scheme, store other values of
some keys, or lack keys whose restart default is not the production value.
`inputs/stars/restart_old_files.txt` names them, with the reason (commented out: what depends
on the star); use it as the `-i` file:

```bash
athena -r old.rst -i $ATHENAK/inputs/stars/restart_old_files.txt mesh/layout_tile=64 ...
```

| key | value | why |
|---|---|---|
| `<rad_vet>/scheme`, `clean_layout`, `clean_rays` | `clean`, `staggered`, `sc` | the old solver and its forms were removed: FATAL without them |
| `<rad_vet>/time2_tableau` | `sdirk2` | the tableaux `hesdirk2` and `trbdf2` were retired (one time integrator for hydro and MHD); files of older trunks with `<mhd>` store `hesdirk2` (NOTE) |
| `<rad_vet>/time_scheme` = `hesdirk2` | `sdirk2` | the old name of `sdirk2` (the value `be` stays); files of older codes store `hesdirk2` (NOTE) |
| `<rad_vet>/time2_k1_stiff`, `time2_k1_redist` | `0` | removed keys; older files store 1.0, 0.1 (FATAL) |
| `<rad_vet>/clean_stag_fwb_stage`, `clean_stag_fwb_t2` | `false` | removed keys; early files of this scheme store true (FATAL) |
| `<rad_vet>/clean_w_fse_tau`, `time2_gtime_mom` | `true` | removed keys; early files may store false (FATAL) |
| `<rad_vet>/time2_gtime_slope`, `time2_gtime_pos` | `true` | removed keys; older files may store false (NOTE, the code runs true) |
| `<rad_vet>/t2_stage_pos` | `true` | removed key: the sdirk2 stage-2 start is always kept positive in E and eint (Time2StagePos); a named key is FATAL, a stored one a NOTE |
| `<rad_vet>/solver_mg_levels` | `2` | early files may store 4 |
| `<rad_vet>/solver_maxit` | `200` | not stored; a restart keeps 800 |
| `<hydro>/fofc` | `true` | older star files may store false (HG, RSG, R136 store true) |
| `<problem>/star_bc_outer` | `outflow` | a file without `star_bc_names` holds the old boundary names (its `outflow` was the removed wind form, rho ~ r^-2 ghosts): FATAL until `star_bc_outer` and `star_bc_names = 2` are named. `copy`, `wind`: FATAL (removed). |
| `<hydro>/merge_lat_mom`, `merge_lat_blockend` | `radial`, `exchange` | commented out, a choice of physics: a stored `rigid` (RSG) or `flat` stays (NOTE) |
| `<rad_vet>/vet_rotate_avg_ema`, `_change_form`, `ring` | not named | stars with rotating rays (HG, RSG, R136 continuations) run the one rotating form, the live ring with the EMA (128, `linear`); a file that stores another form prints a NOTE |
| `<problem>/mlt_src_time` | `stage` | files of the release ccab558ee store `start` (MLT stars) |
| `<mesh>/layout_tile` | the lateral size of the file's MeshBlocks | not stored (block files): the MeshBlock is the tile; name it to keep the answer on a new layout (commented out) |
| `<time>/restart_refill_ghosts` | `false` | some files store true |

A file this code wrote stores every key it read: nothing needs naming (a file of the release
ccab558ee: `mlt_src_time` only).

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
| `rad_vet/transport` | Radiation transport; the scheme needs `implicit`. | `implicit` on a fresh run with a `<rad_vet>` block | all: `implicit` | `rad_vet/rad_vet.cpp` (constructor) |
| `rad_vet/closure` | Only `sc`: the Eddington tensor from the short-characteristics rays, on Cartesian meshes and by the global sweep on spherical polar and the cubed sphere. An older name is read as `sc` (NOTE) only where it ran the same closure: `vet_sc` on a Cartesian mesh, `vet_col` with `vet_gd = true` on a curved one; every other value stops the run. | `sc` | - | `rad_vet/params/rad_vet_params_closure.cpp` (constructor) |
| `rad_vet/closure_form` | How the closure follows the solution in time: only `extrap1` (the time-dependent rays, the moments taken along a line in time between sweeps). A restart file's stored `extrap` or `extrap2` runs `extrap1` (NOTE; named, they stop the run); any other value stops the run (`predict`, `iterate`, `eddington`, `sphere` were removed). | `extrap1` | all: `extrap1` | `rad_vet/params/rad_vet_params.cpp` (constructor) |
| `hydro/reconstruct`, `mhd/reconstruct` | Reconstruction of the fluid sweeps (`dc`, `plm`, `ppm4`, `ppmx`, `wenoz`) on Cartesian meshes and in the cubed sphere's lateral sweeps (its radial sweep is the grid PLM). On spherical polar every sweep is the grid PLM, and with `wb_dirs = all` the well-balanced PLM: there a value other than `plm` stops the run (FATAL). `wb_x1`, `wb_rho`, `wall_wb_onesided` set without `wellbalance_dynamic = true`, `wb_guard_ideal` / `wb_clamp_ideal` with a general EOS, `mhd/fofc_rsolver = hlle` without `fofc`, `mhd/polar_emf_diss` without `use_polar_boundary` stop the run too (they would not act). `time/dt_retry_views = all` stops the run on the cubed sphere (its retried step differs at a ray-set change). | `plm` | not named | `hydro/hydro.cpp`, `mhd/mhd.cpp` |
| `hydro/wb_ext_ref`, `mhd/wb_ext_ref` | Well-balanced x1 PLM at a local extremum of p or e: `true` keeps the background where the background turns round the same way (gas at rest where the radiation force crosses gravity); `false` falls back to plain PLM at every extremum. Not with `wb_plm_smooth` (FATAL). | `false` | not named | `eos/eos.cpp` |

## Rays

| key | meaning | default | production | read in |
|---|---|---|---|---|
| `rad_vet/vet_gd_gl_nmu`, `vet_gd_gl_nphi`, `vet_gd_gl_stagger` | Product direction set: nmu Gauss-Legendre polar nodes times nphi azimuths, alternate rings shifted with `stagger`. 2 pi/nphi must divide the phi extent (FATAL otherwise), except on a 3-D spherical-polar wedge, whose walls are mirror-paired (below). Takes precedence over the other sets. | 7, 18, `true` on a fresh 3-D spherical-polar run; else `vet_gd_geo = 3` (3-D) | all: 7, 18, `true` (126 directions) | `rad_vet/params/rad_vet_params_closure.cpp` (constructor) |
| `rad_vet/vet_gd_ls` | Level-symmetric set LQ_N, N = 6, 8, 10, 12 (N = 10: 120 directions). Naming it together with the product set (`vet_gd_gl_nmu` > 0) is FATAL: name one set (0 = off). | 0 (off) | not named | `rad_vet/params/rad_vet_params_closure.cpp` (constructor) |
| `rad_vet/vet_gd_geo` | Geodesic set, 10 n^2 + 2 directions. | 3 when no set is named | not named | `rad_vet/params/rad_vet_params_closure.cpp` (constructor) |
| `rad_vet/vet_sc_set` | Cartesian meshes: `gd` sweeps the global direction set of the curved meshes (`vet_gd_gl_nmu`, `vet_gd_gl_nphi`, `vet_gd_gl_stagger`, `vet_gd_ls` or `vet_gd_geo`; with none named the geodesic set 4, 162 directions) with its pole on x1, instead of the double-Gauss set about x1. Replaces `vet_ring` (FATAL with it); a mirrored x1 end needs a set with x1 mirror pairs (FATAL otherwise). Read only when named. | double-Gauss set about x1 | not named | `rad_vet/closure/rays/sc_cart_setup.cpp` (constructor) |
| `rad_vet/vet_gd_rotate_dt` | Rotate the direction set every dt_rot of physical time (`auto` = 20 x the first dt; 0 = fixed set). | `0` on spherical polar, else `auto` (fresh runs that name no rotation key) | all: `0` | `rad_vet/params/rad_vet_params.cpp` (constructor) |
| `rad_vet/vet_scatter` | Split the opacity into absorption and electron scattering in the ray source (Ma et al. 2026, eq. 7). Changes only the rays' source function. | true on a fresh run with table opacity and the rays | all: `true` | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/vet_scatter_kappa_e` | Electron-scattering opacity: `const` or `eos` (from the EOS ionisation). | `eos` with a tabulated EOS; `const` otherwise | all: `const` | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/hrflux_rays_td_init` | Start of the time-dependent rays' state I^0 on a fresh run. `static`: the first build's steady sweep of the start state (a radiation field already in equilibrium with the gas: stars, production; IDORT's `IdortInitMode 2`). `local`: I^0 = the cell's E, isotropic (max(E, 0)), so a switched-on source or a set-up pulse starts from the given field (time-evolving tests: bubbles, beam switch-on, breakout, radiation pulses; IDORT's `IdortInitMode 0/1`); its first steps carry a one-off start error, so a fixed-dt ladder from t = 0 measures order ~1 (deck D: 0.8-0.96, `order_time` keeps `static`). A restart file holding I^n starts from it either way; one without I^n (an older code's) starts the rays from its state by the named form (NOTE). Any other value: FATAL. | `static` | all: `static` (not named) | `rad_vet/params/rad_vet_params_closure.cpp` (`ReadClosureKeys`) |

A rotating set (`vet_gd_rotate_dt` > 0 or `auto`) runs one form, with no key: the live ray
ring with the cross-fade, its closure an exponential moving average over the rotated sets
(N = 128). A fixed set has none. The keys of the other forms are removed (below).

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
| `time/cfl_number` | Courant number of the hydro step (per direction); the radiation enters dt by `rad_signal_speed` where it is trapped. | 0.3 on a fresh VET run | all: `0.3` | `mesh/build_tree.cpp` |
| `hydro/merge_lat_mom` | (hydro only.) Group value of the merged lateral cells (`merge_lat_rc`): `radial` keeps M, E, sum V m_r and L_x, L_y, L_z of every group to round-off and a spherically symmetric state unchanged; where uniform density would cost more kinetic energy than the group has, part of the density contrast stays (no momentum is dropped, thermal energy > 0 if it was before). `rigid`: the old Cartesian rigid field, which drops the group's rotation (L lost) where it exceeds half of the thermal energy. `merge_lat_blockend` (`exchange`, also on a restart whose file lacks it, NOTE; `flat`: the old rule, which depends on the MeshBlock layout). `MLATDIAG`: `nfb` (radial: groups without thermal energy before the merge, left to the C2P floors), `amin` (smallest merged share). `radial` records `merge_lat_state` in the restart file. A running `rigid` star restarted as `radial` re-averages its groups in the first step: its kinetic energy changes there once. | `radial`, also on a restart whose file lacks it (a NOTE in the log; name `merge_lat_mom=rigid` to keep the old) | bsg, RSG cs: not set | `hydro/hydro_mergelat.cpp` |
| `hydro/dt_floor_courant` | (also `<mhd>`.) Floor gas (rho < `rad_vet/floorcap_rho`) takes dt <= C / sum_d (abs(v_d) + c_d)/h_d (one Courant bound on the sum of the directions) instead of `cfl_number` per direction, so a floor atmosphere does not set dt; FATAL without `floorcap_rho`. `DTREP` prints `floor=1` for such a binder. Time step only. | 0.6 with `floorcap_rho`, else 0 (off) | all: `0.6` | `hydro/hydro.cpp` |
| `hydro/rad_signal_speed_diff` | (also `<mhd>`.) With `rad_signal_speed = true`: the radiation term of the signal speed weighted by 1 - exp(-x), x = tau_d c_eq / c the grid-scale trapping parameter; untrapped radiation (x << 1) does not limit dt. Time step only (accuracy; at cfl 0.3 stability does not need the radiation term). | true with `<rad_vet>` and `rad_signal_speed` | all: `true` | `hydro/hydro.cpp` |
| `hydro/rad_signal_speed_phase` | (also `<mhd>`.) With `rad_signal_speed_diff = true`: that weight is 1 - exp(-x^2), the in-phase (restoring) part of the radiation-pressure perturbation; the linear weight also counts its damping part, which grows as rho^-1/2 in thin gas. Same weight at x = 1, larger for x > 1. Time step only. Needs `rad_signal_speed` and `rad_signal_speed_diff` (FATAL otherwise). | true with `rad_signal_speed_diff` | all: `true` | `hydro/hydro.cpp` |
| `problem/mlt_src_time` | Time of the MLT source (`mlt_flux_frozen`: the ramp w(t), the `adaptive` closure's F_sub): `stage` takes it at the time of each implicit stage (second order), `start` at t^n for the whole step (first order; under `sdirk2` dt/2 late). A frozen flux without a ramp is the same either way. A restart file that stores `start` keeps it unless `stage` is named; the first step after the switch of an `adaptive` or `pressure` run takes the target of t^n for both ends (NOTE). | `stage` (a restart file without the key too, NOTE) | none of the templates has an MLT flux | `pgen/star_vet.cpp` |
| `rad_vet/time_scheme` | `sdirk2`: two implicit stages per step (Alexander's SDIRK2) with the Heun hydro, second order (the slope-limited exchange where the gas-radiation exchange is stiff); `be`: one backward-Euler solve per step after the hydro stages (first order; the sdirk2 path's backward-Euler step, on every mesh and integrator). | fixed by the mesh, not a choice: `sdirk2` without a polar boundary and with integrator rk2, `be` otherwise; named with the other value: FATAL, stored with it: NOTE | all: `sdirk2` (the templates no longer name it) | `rad_vet/params/rad_vet_params_implicit.cpp` (`ImplicitInit`) |
| `rad_vet/steady_init` | `steady`: before step 1 the radiation is relaxed to the scheme's steady solution in the given gas; `given`: start from the given field. | `given` (star_vet: `steady`) | all: `steady` | `rad_vet/params/rad_vet_params.cpp` (constructor) |
| `rad_vet/steady_dtfac`, `steady_tol`, `steady_n` | Pseudo time step (in units of the first dt), tolerance and pass limit of the steady start. | 1e6, 1e-11, 40 or 50 (problem dependent) | all: `1.0e6`, not named, not named | `rad_vet/params/rad_vet_params.cpp` (constructor) |
| `time/dt_retry` | A cycle whose implicit solve fails (not converged, non-finite, unpaid floor energy) is undone and taken again with a smaller dt. Bitwise: a retry restores the full cycle. | true | all: `true` | `driver/dt_retry.cpp` (`DtRetry`) |
| `time/dt_retry_fac` | dt factor of a retry. | 0.5 | all: `0.5` | `driver/dt_retry.cpp` (`DtRetry`) |
| `time/dt_retry_regrow`, `dt_retry_regrow_slow`, `dt_retry_regrow_hold` | After a cut, the dt cap grows back by `regrow` per accepted cycle after `hold` cycles; an episode that fails again under its cap grows by `regrow_slow`. Every capped cycle prints a CLEAN NOTE (user.hst `dt_capped`). The old `dt_retry_grow`, `dt_retry_ngood` are no longer read (CLEAN NOTE). | 2, 1.25, 0 | all | `driver/dt_retry.cpp` (`DtRetry`) |
| `time/dt_retry_force_cycle`, `dt_retry_force_fac` | Testing: force one retry at this cycle with this factor (the `dt_retry` test). | off | not named | `driver/dt_retry.cpp` (`DtRetry`) |
| `rad_vet/dbg_inf` | Testing: the first stage-1 write-back of this cycle gives one cell a non-finite E iterate. The E floor never raises a non-finite E; the stage is rejected and redone (the `inf_reject` test). | off | not named | `rad_vet/params/rad_vet_params.cpp` (constructor) |
| `rad_vet/dbg_reject`, `dbg_reject_at` | Testing: once in cycle `dbg_reject` a value above its bound, in the solve t2s = `dbg_reject_at` (1 backward Euler, 2 / 3 the stages): the L_z of `flux_cone`'s whole-star rotation in the write-back, + 10: of the stored state's cut, + 20: the write-back's closure. It is rejected (the `state_reject` test). | off, 2 | not named | `rad_vet/params/rad_vet_params.cpp` (constructor) |

## Boundaries

| key | meaning | default | production | read in |
|---|---|---|---|---|
| `rad_vet/implicit_bc_x1min`, `implicit_bc_x1max` | Radiation x1 boundaries: `marshak`, `outflow`, `reflect`, `periodic`, and on x1 an imposed `flux`. The ray sweep needs `x1max = marshak` or `reflect`. | `auto` (from the mesh boundary); star_vet with `implicit_flux_x1min`: x1min `flux` | all: `flux`, `marshak` | `rad_vet/params/rad_vet_params_implicit.cpp` (`ImplicitInit`) |
| `rad_vet/implicit_flux_x1min` | Flux through the inner face (= L/(4 pi r_in^2) for a star). | 0 | per deck | `rad_vet/params/rad_vet_params_implicit.cpp` (`ImplicitInit`) |
| `rad_vet/implicit_flux_x1max` | Incoming bath at the outer Marshak face (0 = vacuum). | 0 | all: `0.0` | `rad_vet/params/rad_vet_params_implicit.cpp` (`ImplicitInit`) |
| `mesh/ix1_bc` ... `ox3_bc` | Hydro boundaries (the templates: `user` in x1, `periodic` in theta and phi). `ix2_bc` = `ox2_bc` = `polar` needs `use_polar_boundary = true`, which needs both on spherical polar (FATAL otherwise). | required | see the decks | `mesh/mesh.cpp` |
| `problem/star_bc_outer` | star_vet top x1 ghosts: `outflow` (the edge cell's rho, eint, v_t copied, v_r copied where it points out, 0 where it points in; `star_bc_outer_r2 = true`: rho ~ r^-2 where it points out), `noinflow` (the scaled initial profile, v_r copied where it points out, mirrored where in), `hse` (the edge cell walked out in hydrostatic balance). `problem/star_bc_names = 2` is recorded on every start (the names of older files: restart table above). | `noinflow`; star_vet with `<rad_vet>` on a fresh start: `outflow` | all: `outflow` | `pgen/star_vet.cpp` (`StarBC`), `pgen/star_wb_defaults.cpp` |

Transverse Marshak faces are not supported by the ray sweep (FATAL).

## Opacity, units and coupling

| key | meaning | default | production | read in |
|---|---|---|---|---|
| `problem/star_nfine`, `star_ic_cols`, `star_ic_rad` | star_vet initial column: points of the fine radial grid the file is resampled on; columns read from the file (5: r rho eint F_r E, a relaxed E; 4: E = a T^4); `file` takes the file's E, `sph1d` replaces E above the photosphere by the 1-D grey transfer solution. | 16384, 4, `file`; a fresh start: 262144 (with `<rad_vet>`), the column count of the file's first data line (5 when >= 5), `file` with 5 columns, `sph1d` with 4 and `opacity = table` | all: 262144, 5, `file` | `pgen/star_vet.cpp` (`UserProblem`), `pgen/star_wb_defaults.cpp` |
| `problem/user_srcs`, `user_hist` | The problem generator's source terms (star_vet: the star's gravity) and history columns. | `false`; star_vet with `<rad_vet>` on a fresh start: `true` | all: `true` | `pgen/pgen.cpp`, `pgen/star_wb_defaults.cpp` |
| `rad_vet/opacity` | `const`, `powerlaw`, `user` or `table` (Rosseland and Planck tables named in `<problem>`). | `table` with `problem/star_opac_table`, else `const` | all: `table` | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/kappa_p`, `kappa_e`, `kappa_f`, `kappa_s` | Constant opacities per unit mass: Planck (emission), energy mean (absorption), flux mean, scattering. | 0, = kappa_p, = kappa_p, 0 | not named | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/c_light`, `arad` | Speed of light and radiation constant in code units. The start-up log compares them with the values `<units>` implies. | required | per deck | `rad_vet/rad_vet.cpp` (constructor) |
| `rad_vet/temp_unit_kelvin`, `rho_unit_cgs`, `kappa_unit` | Unit conversions for the table lookup: K per code temperature, g/cm^3 per code density, code opacity per cm^2/g. | 1.0 | per deck | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/coupling`, `gas_feedback` | Gas-radiation exchange on; exchange acts back on the gas. | true | all: `true` | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/force_reference`, `force_reference_work` | `wb_arad`: well-balanced radiative envelope; the problem generator supplies the reference radiative acceleration, the gas receives only the residual force; its work is paid as `split` (required by the scheme): the gas eint pays the stiff share sigma = 1 - exp(-dt c kappa_P rho (1 + 4 E/eint)) of it, E the rest (second order in time). `wb_level`: the reference on level sets of Phi_eff, rebuilt each step from the force the solve gave the gas; its bins are `wb_level_nbin` bins uniform in Phi_eff on Cartesian meshes and where Phi_eff is not spherical under `wb_dirs = all`, else the x1 shells. `wb_level_nbin` defaults to `<mesh>/nx1` on spherical polar, else nx1/2. A fresh star_vet start without the key takes `wb_level` (cart, sp, cs alike); a restart keeps its stored key; `wb_arad` (time-fixed reference) stays available by name. With x1-shell bins and no pgen reference in Phi_wb (rhse) the steady start gives the first reference. `wb_arad_md` is removed: a run or restart that names it stops (set `wb_level`). | `none` (star_vet fresh start: `wb_level`); `auto` (= `split` there) | all: `wb_level`, `split` | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/e_floor` | Floor of E (code units). | FLT_MIN | all: `1.0e-4` | `rad_vet/grid/rad_vet_geometry.cpp` (constructor) |
| `rad_vet/floorcap_rho`, `floorcap_v` | (also `<mhd>`: the gas energy without \|B\|^2/2.) Floor-gas cap: in cells with rho below `floorcap_rho`, \|v\| is capped at `floorcap_v` (no T cap since 12-13); the removed energy goes to E (momentum is removed and reported). | off | all: `1e-14`, `3e7` | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/floorcap_lz` | The floor-gas velocity cap scales only the momentum without L_z: spherical polar r / theta, Cartesian the part off phi_hat = (-y, x)/R, the cubed sphere the part off phi_hat in the metric of the covariant momentum (`GnomonicPhiHat`, p_phi = m_a phi^a). The phi part is kept, also where it alone exceeds `floorcap_v`, so L_z is exact. (The cap itself measures \|v\| in the metric norm on the cubed sphere.) | true with `floorcap_rho` (recorded; a restart file without it: false) | all: default | `rad_vet/params/rad_vet_params_matter.cpp` (constructor) |
| `rad_vet/floorcap_lz_spin` | With `floorcap_lz`: the floor-gas cap scales the whole velocity (so \|v\| <= `floorcap_v` in floor gas, which then cannot set dt through a kept v_phi), and the L_z X it removes goes to the gas at or above `floorcap_rho` as one rigid rotation dOmega = X/I, I = sum rho V R^2 (per cell, then in a fixed order: layout-invariant in tile mode); E_rad of each receiving cell pays its kinetic-energy change. L_z and E exact, no ledger. FATAL without `floorcap_lz`, or when the cap removes L_z and no gas is at or above `floorcap_rho`. | true with `floorcap_rho` (recorded; a restart file without it: false), and with `floorcap_lz` | all: default | `rad_vet/params/rad_vet_params_matter.cpp` (constructor), `rad_vet/matter/rad_vet_gas.cpp` (`FloorGasCap`) |
| `rad_vet/advect_face` | The normal velocity that carries E through a face: `mean`: of the two cells; `hydro`: the gas's own, the stage's final mass flux over its donor's reconstructed face density (a first-order LLF face: the mean), so radiation and mass see the same divergence, to O(dt^2) (the slip has the hydro step's stage weights, the cells' velocity the implicit solve's). Under `<mhd>` a face with an HLL flux (hlle, llf, HLLE rows at the poles, HLLD without star states, `cs_lowbeta_fallback`, `fofc_rsolver = hlle`), which also moves a density jump: the velocity of a density without one, (S_R v_L - S_L v_R)/(S_R - S_L); where the jump cancels the mass flux to 1e-8, the cells' mean. Physical boundary faces and the face beta term keep the cells' velocity. Costs 6 cell-sized arrays, 3 of them in the scratch arena where it has room (layered mesh: 1 more, and an exchange of v_1 across the interfaces per stage; cubed sphere: 3 more, and an exchange of v). FATAL with refined (SMR) meshes, other integrators than rk1, rk2, rk3, the cubed sphere without its shared seam flux (`<hydro>` with another `reconstruct` than plm), and `<hydro>` solvers other than hllc, lhllc, advect. Read only when named. | `mean` | - | `rad_vet/params/rad_vet_params.cpp`, `rad_vet/solve/rad_vet_imex.cpp` (`FaceSlip`) |
| `rad_vet/lz_return` | Where the L_z goes that the thin share takes off the cells' F_phi rows (spherical polar, cubed sphere): `ring`: back into the F_phi of its ring; `star`: to all gas as one rigid rotation (`lz_spin`; FATAL on a Cartesian mesh and with `gas_feedback = false`), except from cells of chi_T dl > 1 (dl the cell's light-crossing width of all its faces, CellThinW), which keep `ring`; a rotation of more than 1e-8 of the gas's internal energy rejects the solve (a smaller dt does not shrink a rotation that comes from the gas's own fast spin: FATAL). For stars that do not rotate: in a rotating one `star` moves L_z from the envelope to the whole star (15-24 % of the radiative L_z loss in a small test). A NOTE at cycle 10 and every 1000 cycles prints its rate beside the radiation's. Read only when named. | `ring` | - | `rad_vet/params/rad_vet_params.cpp`, `rad_vet/solve/rad_vet_flux.cpp` (`HrCellFlux`) |
| `hydro/dfloor`, `pfloor`, `tfloor` | Hydro floors. `hydro/floor_pay = rad_column` pays the internal energy they create from the radiation (needs `hydro/eos = general`). | FLT_MIN | per deck | `eos/eos.cpp`, `hydro/dual_energy.cpp` |
| `hydro/floor_pay_skip`, `mhd/floor_pay_skip` | Pay also the energy that the density floor and the velocity ceiling change. Needs `floor_pay`. | true (general EOS with `<rad_vet>`; a restart whose file lacks it: true with a NOTE) | all: `true` | `hydro/dual_energy.cpp` |
| `hydro/floor_from_ekin` | (hydro only.) General-EOS hydro: the primitive recovery keeps E; the velocity ceiling's kinetic energy becomes heat, and a kinetic-energy-dominated cell below e(rho, tfloor) pays the deficit from its own r and theta kinetic energy where that covers it. The phi momentum (L_z) is never scaled (where the phi part alone exceeds `vceil`, the r / theta part goes to 0 and \|v\| = \|v_phi\| may stay above `vceil`; Cartesian phi_hat = (-y, x)/R); cells it cannot pay take the floors as before (paid by `floor_pay`). Removes r / theta momentum there (booked: `CLEAN FLOORMOM`). FATAL with another EOS or `dual_energy`. | false (recorded); star_vet with `<rad_vet>` on a fresh start: true with `eos = general` and no `dual_energy` (elsewhere not set) | not named (the fresh default) | `eos/eos.cpp` (constructor) |
| `hydro/dfloor_flux_limit` | (also `<mhd>`: the mass flux carries the gas's specific energy only; the field's energy flux and the EMFs stay.) Scale back the outflow of a nearly empty cell so its density stays above the floor (both neighbours see the same flux; a face scaled to zero mass flux keeps only its normal momentum flux, as a closed wall); the cell's momentum but its L_z part is scaled by the same factor, E fixed (the kinetic energy becomes heat); the momentum taken along P (Cartesian: all, spherical polar / cubed sphere: m_r) goes by a face floor flux to the cells the outflow went to (a physical face's share leaves the mesh), so P stays exact; a receiver takes a share only if it is at least as dense as the donor, and only as much as adds at most 1e-2 of its internal energy as kinetic energy (the rest is not moved, counted at the end of the run, `p_ledger` flr). `hydro/dfloor_flux_pass = false`: the momentum taken vanishes (the old sink). | true with `<rad_vet>` (adiabatic, uniform mesh) | all: `true` | `hydro/hydro.cpp` |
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
| `rad_vet/vet_gd_halo_ipc` | Same-node ray halo exchange through CUDA/HIP IPC instead of MPI (off-node partners always take MPI); results are the same either way. `false` saves the IPC buffers: with `time/dt_retry_host = true` it fits the layered AC64 deck on 2 x A100-40 instead of 4 (bitwise to 4 GPUs, ~1.4 GB headroom; the two keys cost ~2.8 % at 4 GPUs). | `true` on CUDA / HIP without a theta wall | not named | `rad_vet/params/rad_vet_params_closure.cpp` (constructor) |
| `time/dt_retry_host` | The dt_retry clones in pinned host memory (`true`; `m1`: the radiation's clones only) instead of on the GPU: the same bytes are restored, so results are bitwise. Use it to fit a deck on fewer GPUs (with `rad_vet/vet_gd_halo_ipc = false`, AC64 on 2 x A100-40). | `false` (read only when named) | not named | `driver/dt_retry.cpp` |
| `mesh/layout_tile` | Tile size N for `tile` mode. N dividing `<meshblock>` nx2 and nx3 (FATAL otherwise); a tile smaller than the MeshBlock needs one MeshBlock along x1 or `layout_tile_x1` (rad_vet). Recorded. Without it (restart of an older file) the MeshBlock is the tile. | fresh start: `16`, so every layout of whole 16 x 16 tiles gives the same answer without naming it; the square lateral MeshBlock where such tiles do not fit (lateral size not a multiple of 16, more than one MeshBlock along x1, SMR/AMR, an odd number of MeshBlocks on a periodic line) | `128` | `mesh/mesh.cpp` (constructor) |
| `mesh/layout_tile_x1` | x1 length L of the tiles (`tile` mode): the mg x1 lines (block-Jacobi at the segment ends), the E floor's radial column and the sums (VetLayReduce, HistSums) work on x1 segments of L cells, so every split along x1 into whole segments gives the same answer (bitwise). L divides `<meshblock>` nx1. Recorded (in the rst). With more than one MeshBlock along x1 it must be named (rad_vet FATAL otherwise; `0` accepts a split-dependent answer). | unset: the MeshBlock's x1 extent | `32` | `mesh/mesh.cpp` (constructor), `rad_vet_params.cpp` |
| `mesh/layer_f`, `layer_x1` | Layered mesh: x1 layers of MeshBlocks, each with its own uniform lateral resolution. `layer_f` = f_0:f_1:... is each layer's lateral coarsening from x1min up (powers of 2, neighbours differ by at most 2, the finest 1); `layer_x1` the interfaces (one fewer; lists separated by `:` or `,`), on MeshBlock x1 edges unless `layer_rows` is named. Not multilevel: every MeshBlock has the same cells; the coarse-fine faces are x1 faces, their fluxes the sums of the fine faces (mass, energy, radial momentum and L_z exact). Hydro, MHD and `<rad_vet>` on Cartesian, spherical-polar and cubed-sphere meshes; FATAL on a 1-D mesh and with refinement, `<radiation>`, `<hydro>` with `<mhd>`, particles, self-gravity, `merge_lat`, the shearing box and the implicit transverse conduction. Recorded. | unset (uniform mesh) | not named | `mesh/mesh_layers.cpp` (`Mesh::LayerSetup`) |
| `mesh/layer_f1` | x1 coarsening of each layer (one per layer, powers of 2, the finest 1, neighbours 2:1, in any combination with the lateral step). An x1 ghost across a 2:1 x1 interface is the other layer's own cell with its true geometry (spherical polar, cubed sphere, Cartesian). Excludes `layer_rows`. | all 1 | not named | `mesh/mesh_layers.cpp` |
| `mesh/layer_rows` | k_0:k_1:...: layer l is k_l MeshBlock rows of `<meshblock>` nx1 cells over its own x1 extent, so the interfaces (`layer_x1`) sit anywhere and the layers' x1 spacings may differ by any ratio. The counts sum to `<mesh>/nx1` / `<meshblock>/nx1`. | unset | not named | `mesh/mesh_layers.cpp` |
| `mesh/layer_order` | MeshBlock order of a layered mesh: `row` (row by row along x1) or `column` (each rank's MeshBlocks span every row of its lateral columns). A restart keeps the file's order (a different one is FATAL). | `row` | not named | `mesh/mesh_layers.cpp` |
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
| `time/ndiag` | Print the cycle line every N cycles. | 1 | all: `50` | `driver/driver.cpp` |
| `hydro/floor_audit` | Print the floor events and their payment every N cycles (`floor_audit cycle` lines). Needs `eos = general`. | 0 | all: `1` | `hydro/dual_energy.cpp` |
| `hydro/floor_audit_worst` | With each `floor_audit` report, every rank prints its cell of the largest energy the inversion created ((E_after - E_before) x vol): its place and its density, total / internal energy, kinetic energy by component and potential before and after (`floor_audit_worst` lines). No effect on the state. Needs `floor_audit`. | false (read only when named) | not named (diagnosis) | `hydro/dual_energy.cpp` |
| `hydro/dt_report` | Print every N cycles which cell and term set dt (`DTREP`, `DTREG`; RUN.md section 5). No effect on the state. | 0 (read only when named) | not named | `hydro/hydro.cpp` |
| `time/nan_check_cycles` | Check the state for NaN every N cycles and stop if found (0 = off). | 100 | all: `100` | `driver/driver.cpp` |

## Removed keys

These keys were removed: the code runs the value given here (the production value, one code path).
**Naming a removed key with that value is accepted; naming another value (deck or command line)
stops the run (FATAL), with the name of the value the code runs.** A value only the restart file
holds (no deck or command line names the key; also a default an older code recorded) prints a
NOTE with the stored value and the value the code runs, and the run continues with the latter.
This is also the only protection
of decks this list was not checked against: the proof that nothing used another value covers the
test suite, the star templates, the RSG / HG / HG262 / R136 continuations and the IA123 decks,
not every deck of a user. A restart file of an older code that does not hold such a key
prints one NOTE with the keys and values the code runs.

| removed key = value | | |
|---|---|---|
| `be_legacy` = `false` | `chat_over_c` = `1` | `clean_bc` = `halfrange` |
| `clean_bc_area` = `true` | `clean_bicg_stall_fac` = `0.99` | `clean_bicg_stall_its` = `0` |
| `clean_conv_est_f` = `false` | `clean_cs_lz_abs` = `2` | `clean_cs_lz_bnd_free` = `true` |
| `clean_face_area` = `false` | `clean_face_hctau` = `true` | `clean_face_jse` = `true` |
| `clean_face_jse_cell` = `false` | `clean_face_opac` = `harmonic` | `clean_fill_cs_remap` = `false` |
| `clean_fill_passes` = `8` | `clean_gas_newton_switch` = `4` | `clean_gas_newton_switch_min` = `6` |
| `clean_gas_secant` = `max_stage2` | `clean_gas_tfloor` = `true` | `clean_halo_direct` = `true` |
| `clean_init_cnorm` = `1e-10` | `clean_layout` = `staggered` | `clean_lin_cnorm` = `1e-10` |
| `clean_lin_pass` = `true` | `clean_maxpic` = `12` | `clean_nl_norm` = `global` |
| `clean_pass_damp` = `0` | `clean_pred_stage` = `false` | `clean_pred_xch` = `true` |
| `clean_predict` = `true` | `clean_ray_cut_margin` = `10` | `clean_ray_cut_taumin` = `0` |
| `clean_rays` = `sc` | `clean_retry_budget` = `true` | `clean_ring_jmin` = `true` |
| `clean_rot_ring_fill_rst` = `true` | `clean_rst_mshare` = `true` | `clean_source_convex` = `true` |
| `clean_stag_central` = `true` | `clean_stag_colflux` = `false` | `clean_stag_csvec_radial` = `true` |
| `clean_stag_eicarry` = `true` | `clean_stag_flim` = `false` | `clean_stag_fs_line` = `pcr` |
| `clean_stag_fs_pcr` = `true` | `clean_stag_fs_pcr_cs` = `true` | `clean_stag_fwb_cart` = `false` |
| `clean_stag_fwb_stage` = `false` | `clean_stag_fwb_t2` = `false` | `clean_stag_lat_sums` = `true` |
| `clean_stag_mg_color` = `mirror` | `clean_stag_opac_drag` = `true` | `clean_stag_opac_update` = `true` |
| `clean_stag_pcr` = `true` | `clean_stag_rayratio` = `false` | `clean_stag_tie_gid` = `true` |
| `clean_stag_vimp` = `true` | `clean_stag_vimp_cs` = `true` | `clean_stag_xdonor` = `lag` |
| `clean_stag_xsrc` = `true` | `clean_stall_fac` = `0.5` | `clean_troot_rtol` = `1e-13` |
| `clean_vel_settled` = `false` | `clean_w_face_min` = `false` | `clean_w_fse` = `true` |
| `clean_w_fse_tau` = `true` | `clean_wb_fct` = `true` | `clean_wb_floor_fail` = `false` |
| `clean_xt_cons` = `false` | `clean_xt_exact` = `cons` | `clean_xt_norm` = `false` |
| `dbg_energy_tally` = `false` | `doppler_face` = `donor` | `floorcap_mesh_vol` = `true` |
| `flux_cone_gas` = `false` | `flux_cone_line` = `false` | `fwb_line` = `false` |
| `implicit_am_cs` = `true` | `implicit_enthalpy` = `plm` | `implicit_pos_floor_cons` = `true` |
| `implicit_pos_floor_gas_keep` = `1` | `implicit_pos_gas` = `true` | `implicit_pos_gas_cons` = `true` |
| `implicit_pos_gas_frac` = `1e-3` | `implicit_predictor` = `step` | `implicit_predictor_tcap` = `1.1` |
| `polar_ring_avg` = `false` | `restart_pack_per_mb` = `true` | `rsla_force` = `false` |
| `rsla_vmax` = `-1` | `rsla_warn` = `0.1` | `scaled_prefactor` = `20` |
| `scheme` = `clean` | `time2_be_only` = `false` | `time2_cfl_post` = `true` |
| `time2_face_fct` = `true` | `time2_fref_wacc` = `true` | `time2_gtime_mom` = `true` |
| `time2_k1_redist` = `0` | `time2_k1_stiff` = `0` | `vet_axis` = `flux` |
| `vet_col_lat_cut_thin` = `1` | `vet_gd_halo_compact` = `2` | `vet_gd_rotate_align` = `true` |
| `vet_gd_rotate_stretch` = `0.02` | `vet_gd_rotate_t0` = `0` | `vet_gd_rotate_xfade_m` = `0` |
| `vet_gd_twin` = `false` | `vet_interp` = `auto` | `vet_rotate_avg_ema_change` = `0.05` |
| `vet_rotate_avg_ema_change_j` = `true` | `vet_rotate_avg_ema_dema` = `false` | `vet_rotate_avg_ema_diag` = `0` |
| `vet_rotate_avg_ema_lc` = `0` | `vet_rotate_avg_ema_tau` = `0` | `vet_rotate_avg_weight` = `j` |
| `vet_scatter_form` = `ma` | `vet_scatter_j` = `relaxed` | `vet_seg` = `jump` |
| `vet_seg_plateau` = `false` | `vet_source_noesrc_h2be` = `true` | `vet_tensor` = `full` |
| `zalesak_active` = `true` | `zalesak_halo_skip` = `true` |  |

The keys of the other schemes and closures, the face-flux solve and its bounds, and the
choices the one scheme fixes are removed the same way:

| removed key = value | | |
|---|---|---|
| `clean_stag_freal` = `false` | `clean_stag_fwb` = `false` | `clean_stag_fwb_ring` = `false` |
| `closure_consistency` = `false` | `csc` = `false` | `csc_zones` = `false` |
| `face_ray_tau` = `half` | `face_thin` = `true` | |
| `flux_cone` = `true` | `flux_cone_emax` = `false` | `flux_cone_lz` (no effect) |
| `force_reference_work_stiff` = `true` | `gas_opac_passes` = `3` | `hrflux` = `true` |
| `hrflux_budget` = `true` | `hrflux_expo` = `false` | `hrflux_face_f` = `true` |
| `hrflux_gd_consistency` = `true` | `hrflux_gd_extrap` = `true` | `hrflux_pass0_budget` = `false` |
| `hrflux_pass_contract` = `true` | `hrflux_pi_tau` = `true` | `hrflux_rays` = `gd` |
| `hrflux_rays_td` = `true` | `hrflux_rays_td_bdf2` = `false` | (`hrflux_rays_td_init`: a key, above) |
| `hrflux_rays_td_sdirk2` = `true` | `hrflux_sweeps` = `1` | `hrflux_telegraph` = `true` |
| `hrflux_trunk_telegraph` = `true` | `implicit_hold` = `true` | `implicit_pos_floor` = `true` |
| `lz_spin` (no effect) | `lz_telescope` = `false` | `newton_closure_budget` = `true` |
| `newton_conv` = `budget` | `newton_maxnorm` = `true` | `ray_cut` = `true` |
| `solver_sweep` = `rb` | `time2_auto_be` = `16` | `update_exchange_local` = `true` |
| `update_mcap` = `false` | `vet_bc_bath` = `true` | `vet_bc_diff` = `face` |
| `vet_bc_inner` = `auto` | `vet_bc_reflect` = `auto` | `vet_gd` = `true` |
| `vet_gd_allow_clamp` = `false` | `vet_gd_inner` = `auto` | `vet_gd_rotate_every` = `0` |
| `vet_gd_theta_seam_sym` = `true` | `vet_gd_wall_interp` = `true` | `vet_gd_wall_sym` = `true` |
| `vet_rotate_avg` = `0` | `vet_source_noesrc` = `false` | `wb_level_bins` = `auto` |

Removed keys whose value follows from the run (FATAL when named otherwise):

| key | the rule |
|---|---|
| `ring` | `live` with a rotating set, else `off` |
| `vet_rotate_avg_ema` | 128 with a rotating set, else 0 |
| `vet_rotate_avg_ema_change_form` | `linear` |
| `vet_gd_rotate_axis` | `3d` on the cubed sphere, `z` on spherical polar |
| `vet_gd_rotate_xfade` | true with a rotating set |
| `vet_rotate_advance` | true with a rotating set |
| `vet_rotate_avg_ema_wb` | with a rotating set: true on the curved meshes, else false |
| `vet_gd_band_global` | true on a full sphere |
| `vet_gd_rotate_slope`, `vet_gd_rotate_slope_frac` | none: the slope correction of a Cartesian rotating set without the ring was removed (a rotating Cartesian set runs on the ring) |
| `implicit_predictor_order` | 2; an older restart file's value is read as the layout of its records |

Removed keys that stop the run when named (a value only the restart file holds: a NOTE):
`clean_stag_fschur`, `clean_stag_fsweeps`, `closure_sphere_radius`, `csc_*`,
`hrflux_kappa_max`, `hrflux_pc_columns`, `hrflux_ray_drag`, `hrflux_rays_td_bdf2_ratio`,
`hrflux_table_mb`, `opac_abs_*`, `time2_dbg_fail`.

Removed without effect (named: listed at the start, any value): `advect_split`, `implicit_gas_src`,
`implicit_cs2_vimp_npass`, `implicit_vimp*`, `implicit_recon`, `implicit_solver`, `implicit_offdiag`,
`implicit_trans_limit`, `clean_stag_upwind_central`, `time2_enth_be`, `time2_accept_fallback`, `time2_adm_poslim`,
`time2_one_pass_safety`, `time2_pred_cap`, `time2_vet*`, `cs_seam_avg`, and `vet_gd_twin_*`.
Removed choices: `vet_sc_kernel` (FATAL when named).

The star_vet options no deck or test used were removed (12-13, CLEAN6; Claude Opus 5.5 for
Jing-Ze Ma) the same way: one table in `pgen/star_vet.cpp` (`kRemoved`). `(none)`: any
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

- `flux_balance_lat` (default true on the cubed sphere, also on a restart whose file lacks it, with a NOTE in the log: name `flux_balance_lat=false` to keep the old; cubed sphere only, else FATAL): a spherically symmetric radiation pressure pushes the gas along r alone, the same in every cell of a shell. Lateral faces: their cells' lateral stress sums are projected perpendicular to each cell's radial direction (without it a constant lateral force of O(dtheta^2) of the radial one, at every radius, with the cube's symmetry: the interior m = 4 pattern). Radial faces: the normal stress takes the hydro's area r^2 Omega instead of the vector area r^2 |S| (without it a smaller panel pattern of the radial force). Test `shell_force_cs`.
- `face_xdonor_freeze` (0 = off, default since 12-13; was 4): the pass from which the donor form of the off-diagonal stress is held. A hold makes the converged state depend on the pass history; decks that name a value keep it.
- `closure_c1_line` (true; USER 12-13): C1 of both SDIRK2 stages on the line of the stages' sets, second order in time; `false` (the default from 351e90c16 to 12-13) takes C1 from the newest set, an O(dt) in order_time (E 1.5/1.4/1.3). A restart of a run that stored `false` keeps it and says so (CLEAN WARNING).
- `closure_w_c0` (0.3), `closure_w_c1` (0.6): thresholds of the weight of the kinetic share.
- `face_average` (`depth`): how a face averages its two cells in the radiation force. `split`: the opacity of an inner x1 face is the distance-weighted harmonic mean, of the other faces the plain mean, D E at the theta and phi faces of spherical polar the plain mean; `depth`: the opacity of every inner face (x1, theta, phi; Cartesian, spherical polar, cubed sphere) and D E by the half cells' optical depths, each cell's own distance centre - face (a stretched theta, the rows beside a pole, a cubed-sphere seam along the face's normal), so a uniform opacity stays exact; the rays' energy flux at the theta and phi faces then also takes the x1 and Cartesian faces' form (`RayFaceDepth`; its share of the face sum stays smooth where the sideways flux passes 0; known limit: the sideways light out of a glowing cell 0.3 to 3 deep between thin ones is up to 33 to 41 % low). With `split` an opaque cell's force is wrong where the opacity changes by R from cell to cell: along x1 low by 4 R/(1 + R)^2 (1.5: 4 %, 3: 25 %), sideways (1 + R)/(2 R) of chi F/c in the opaque cell and (1 + R)/2 in its neighbours. Tests `x1_force`, `lat_force`, `lat_dark`.
  Old names, each for one of the two, still read (neither changes the rays' energy flux): `face_opacity_x1` (`harmonic` | `arithmetic`), `face_pressure_lat` (`mean` | `depth`); one that contradicts `face_average` stops the run. An older restart file stores them: to continue it with `face_average = depth`, also name each stored one with its `depth` value (`arithmetic`, `depth`). Both old names go once `depth` works on the cubed sphere.
- `face_surface` (false, read only when named): an opaque cell shines into thin gas beside it from its surface, not from its centre, in the energy flux and in the pressure at the face (SCHEME.md). Only with `face_average = depth`; spherical polar and Cartesian, also with `layer_f`; FATAL on the cubed sphere and with SMR. Test `face_surface`.
- `face_donor_both` (false, read only when named): the share of the rays' own sum in a face's flux takes both cells as donors, each by its half range of directions, so the flux doesn't jump where it changes sign. Only with `face_surface = true`, else FATAL; meant to be used together with it.
- `closure_ray_min`, `ray_cut_wait`, `ring_fuse`, `vet_gd_band_exact` (true: the raw global band sends only the values the sweep reads; bitwise to false): ray-sweep details.
- `ray_foot` (`corners`; read only when named): the intensity with which a ray enters a cell. `corners`: interpolated between the four cells around the foot point; `overlap`: the mean over the part of the upwind shell that the cell covers as seen along the ray, from a table made once (`rays/sc_overlap.cpp`): each cell's light goes on whole, so light is kept per shell and direction to round-off, except on the first shell of the outward sweep, which keeps `corners`, and across the wedge's walls, where the directions are mapped. The cells' limited slopes are part of the mean. Any increasing radii: the tables are made at the mesh's own ratios of neighbouring radii if these are few (logarithmic shells: one table), else at steps of 0.15 cells (0.25 if no two shells are closer than 0.45 cells) with the straight line in the ratio's square between two tables, which keeps the light and the weights >= 0 exactly; the start prints their number and size. At every build each donor cell must be read in full (to 1e-12 of its own area, the slopes' moments to 1e-13 of a cell), counting the readers that a mesh without walls would have beyond them; else the run stops (a wedge with a wall about 20 degrees or less from a pole can stop too, seen where its phi cells do not divide the full circle; cause not known yet). The tables are made on the device, the mesh's sines and cosines on the host in extended precision (x86: 80 bit, ARM: 128 bit), so x86 and ARM builds differ in the last digits and a restart on the other machine is not bitwise. Making them needs more device memory than they take (A100: 4.4 GiB for t9l62's 1.9 GiB; 10.7 GiB for 5.4 GiB on a part of bsg's shells). On x1 layers (wedges only) the tables' steps are in each layer's own cells, and each 2:1 interface has a table of its own between the coarse and the fine cells. A run stops with "too many donors" from 2^30 band cells x directions on a rank (a column of blocks counts once; on layers once more next to a coarser layer, four times more next to a finer one; on a mesh with three widths every column of the middle width counts six times). With MPI it also stops if blocks x band cells x directions on a rank reach 2^31. It needs fixed directions; on spherical polar also a 3-D wedge or the whole sphere and `layout_invariant`; on the cubed sphere (`rays/sc_cs_overlap.cpp`) one MeshBlock along x1. Any other run stops with an error. On a Cartesian mesh, where the cells tile the plane already, `overlap` scales a cell's two slopes together, so that no intensity becomes negative, and keeps the light next to an open side wall (`rays/sc_foot.hpp`). On the whole spherical-polar sphere the band of neighbour cells is half a ring deep (a cell at a pole reads all around it), which takes memory: few large MeshBlocks per GPU are best. A lateral read clamped to the band stops the run. `verbose` >= 2 prints the light balance of every sweep (`CLEAN FOOT`).
- `ray_cut_r` (0.003): the ray cut's trigger, a column's lowest cell with |grad S|/(chi S) >= this (SCHEME.md, where the rays start; the closure error below the cut is of the order of its square). 0.01 before 2026-11-26: a restart file that holds 0.01 keeps it, with a NOTE (name `ray_cut_r=0.003` to switch); one without the key takes 0.003, with a NOTE.

Solver internals (in brackets the templates' values): `newton_conv_max`
(1e-7; 1e-5 before 2026-12-07: a restart file that holds 1e-5 keeps it), `newton_conv_kappa`,
`solver_tol`, `newton_tol`, `solver_maxit` (200), `newton_maxit` (200),
`solver_mg_levels` (default 2, the levels of the
multigrid preconditioner),
`implicit_resid_fatal`, `time/dt_retry_views`, `time/dt_retry_host`, `time/restart_refill_ghosts`
(false: restarts are bitwise).

Tests and diagnostics: `dbg_inf`, `dbg_reject`, `dbg_reject_at`, `update_floor_diag`,
`implicit_timers`. State kept in restart files: `rst_version`, `ray_cut_now`,
`ray_cut_count`.

Removed study and debug keys stop the run with a message when named with another value than
their old default (`CheckKeys` in `rad_vet/params/rad_vet_params.cpp` lists them); keys of the
removed solvers that old decks and restart files carry are accepted without effect (listed at
the start): also `vet_col_*` (`vet_col_axis` only `radial`, `vet_col_every` only 1), `vet_every` (only 1), `vet_source`, `vet_gd_replace`,
`vet_gd_tangential`, `vet_gd_rotate_slope_reuse`, `time2_vet_source*` and `cs_vertex_mono*`.

Keys that are never read are listed by the `never read` warning after the first cycle.
