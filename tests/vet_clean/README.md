# VET radiation test suite

A self-contained CPU test suite for the VET radiation scheme: one command, a PASS / FAIL
line per test. The quick subset has 79 tests, the full suite 274 (a few of them have
no bound and only print numbers). The 13 of `ON_DEMAND` in `run_tests.py`, which compute a
reference or print tables and judge nothing, run only when `--only` names them. The tests that ask for the same bits on different numbers of
ranks (`SAME_ON_RANKS` in `run_tests.py`) name as many `ray_lc_leaves` as the ranks they compare; the default gives round-off there.
A test that misses its bound stays a FAIL. A `KNOWN` is a limit that is written down with its cause
in `ref/references.json`.

```bash
# build a CPU binary (into build_vettest/) and run the quick subset
tests/vet_clean/run_tests.sh --quick
# or test a binary you built yourself
tests/vet_clean/run_tests.sh --exe build_cpu/src/athena            # full suite
tests/vet_clean/run_tests.sh --exe build_cpu/src/athena --only restart_sp,dt_retry
```

Requirements: python3 with numpy (nothing else), and for `--build` CMake, MPI (`mpicxx`) and
a C++17 compiler. The binary needs only the built-in problem generators, so the default
build (no `-D PROBLEM`) is enough. Every test runs on one MPI rank with
OpenMP threads, except `mpi_ranks` (2 ranks), which compares the dumps and `hydro.hst`
(the sums of `user.hst` depend on the order of the ranks' partial sums).

Options (`run_tests.py --help`): `--jobs N` tests at the same time (default: cores / 4),
`--star-exe PATH` a binary built with `-D PROBLEM=star_vet` (for `star_smoke`, `mlt_time` and
`wb_star`, which are skipped without it), `--threads T` OpenMP threads per run (default 4; on a shared node cap `--jobs`, the default
takes every core), `--workdir DIR` (default
`./vet_clean_runs`), `--keep` (keep the run directories of passed tests; failed tests are
always kept), `--record FILE` (write every measured number to a JSON file), `--keys
'block/key=value ...'` (extra input keys for every run, e.g. to test a new key on the whole
suite; a test's own settings win).

Exit status: 0 if all tests pass, 1 otherwise. A test whose run fails (non-zero return code)
is a FAIL with the path of its `run.log`.

## What the tests check

| test | deck | what | criterion |
|---|---|---|---|
| `conservation_sp` | `shell_sp` | closed rotating shell, 3-D spherical polar, 40 cycles (16 quick): total energy (gas + radiation), mass, total L_z | dE/E, dM/M, dLz <= 1e-13 |
| `conservation_cs` | `shell_cs` | the same on a cubed sphere, 12 cycles | as above |
| `layer_lz` | `shell_sp`, `shell_cs` | the closed rotating shells with 2:1 layers, 12 cycles: sp with periodic theta, cs, both also with the thin share forced, with and without layers; L_z of gas + radiation without the ledger | dE <= 1e-13; dLz_gr (whole run) and dLz_gr1 (from the end of step 1): 1e-13 where the thin weight w is 0, else 3 x the measured loss of the thin share, which is booked in the ledger and not returned to the gas |
| `layer_sc6` | `shell_sp`, `shell_cs` | 4 cycles of the closed rotating shells on 2:1 lateral layers, on layers with `layer_f1`, with several MeshBlocks along x1, with poles, and with a layer coarser in angle but finer along x1; ranks and restart | dE, dM <= 1e-13; bitwise; dLz_gr, dLz_gr1 as `layer_lz` |
| `bath_thin` | `bath_uniform` | a bath 1e4 times the flux on thin cells of a slab, steps of 1e4 light-crossings, from above and from below; blocks, ranks, restart, retry | E in balance at the open face within 1e-3, no swing in time (1e-6): the rest bitwise |
| `layer_phi` | `bath_uniform` | a mirror-symmetric streaming field on a wedge with layers 2:1:2 and with rows 1:2:1 in column order, 1 and 4 ranks | the sideways momentum in every shell <= 6e-8 with old light (one float rounding, 2^-24), <= 1e-14 without it; ranks bitwise |
| `layer_face` | `rad_diffusion`, `shell_sp` | `advect_face = hydro` at a 2:1 interface: E moves with the velocity of the mass flux; ranks, restart, forced retry | entropy error <= 1e-4; dE, dM, dLz <= 1e-13; bitwise |
| `mpi_ranks` | `shell_sp`, `shell_cs` | 2 MPI ranks against 1 on the same MeshBlocks, 6 / 4 cycles: the `floorcap_spin` keys on both meshes (every `CLEAN` counter and report line on) and `floor_pay` with `floor_audit_worst`; the star keys with 4 blocks on 2 ranks against 1 block; dumps and hydro histories bitwise. Needs an MPI build and launcher (`--mpirun`), else skipped | maxdiff = 0, no `CLEAN WARNING` |
| `conservation_lz` | `shell_sp`, `shell_cs` | the rotating shells with the L_z-exact floor caps on (`floor_from_ekin` with `vceil = 5e-3`, the floor-gas cap `floorcap_lz` on every cell), 40 / 12 cycles; restart 8 + 8 and a forced dt_retry (factor 1) with the same keys | dE, dM, dLz <= 1e-13 on both; dLz_gr is reported only; restart and retry bitwise; no `CLEAN WARNING` |
| `floorcap_spin` | `shell_sp`, `shell_cs` | the `conservation_lz` keys + `floorcap_lz = false` with `floorcap_rho = gas_rho` (cells that thin below the IC density are floor gas, capped at 5e-3; the L_z the cap removes booked in the L_z ledger, none to other gas), 40 / 12 cycles; restart 8 + 8, a forced dt_retry (factor 1), 1 vs 1 x 2 MeshBlocks in tile mode | dE, dM, dLz (ledger) <= 1e-13 on both; capped cells > 0; restart, retry and layout bitwise; no `CLEAN WARNING` |
| `floor_dt` | `shell_sp` | `hydro/dt_floor_courant = 0.6` with floor gas (`floorcap_rho = 100`), 16 cycles; restart 8 + 8 and a forced dt_retry | dE <= 1e-13; restart and retry bitwise; dt_gain reported; no `CLEAN WARNING` |
| `merge_lat` | `merge_sp`, `merge_cs`, `shell_sp` | merged lateral groups (`hydro/merge_lat_rc`, f = 4, 2, `merge_lat_mom = radial`): cell noise (density x 1e6, supersonic) 200 / 100 cycles on both meshes, radial flow, the radiating shell; `rigid` on the same noise | dM, dLz, dE, every group's change of M, E, sum V m_r, L and the lateral velocity of a radial flow <= 1e-13; restart, forced dt_retry, 1 vs 2 x 2 MeshBlocks (sp) bitwise; `rigid` must drift in L_z (>= 1e-8) |
| `restart_sp` | `shell_sp` | 16 cycles straight vs 8 + restart + 8, the file from a run of its own (other tests: from the straight run at its middle) | every dump and history row identical (difference 0) |
| `restart_cs` | `shell_cs` | 8 straight vs 4 + restart + 4 | identical |
| `restart_first` | every deck with `<rad_vet>` but `star_small` | 3 cycles straight vs a restart from the file of cycle 0 (the other tests: from a later file) | identical |
| `restart_packed` | `shell_sp` | 4 MeshBlocks on 2 ranks, 4 cycles, a plain and a packed restart file (`<output>/compress`) of cycle 2 continued on 4 ranks and on 1 (needs MPI) | bitwise equal to the straight run; packed file smaller; no `CLEAN WARNING` |
| `rot_restart`, `rot_bath_rst` | `shell_cs`; `shell_sp`, `shell_cs` | a rotating shell with stored light: 8 steps straight against 4 + a restart, and a forced retry; 2 + restart + 2 steps with a radiating top on 4 ranks | bitwise; no `CLEAN WARNING` |
| `x1_force`, `x1_step` | `nlte_eps1e-1`; an opaque isentropic layer | the force on an opaque cell of a steep column; steps of 2:1 in dr | v = kappa F/c dt; the steps leave no wave of first order |
| `advect_face_all`, `advect_face_cs`, `advect_face_mhd` | boxes and shells | `advect_face = hydro` with every Riemann solver, across the cubed sphere's seams and under `<mhd>` | radiation and mass see the same divergence; the bounds of `references.json` |
| `wb_ext` | a column over a potential with a bottom and a top | `wb_ext_ref`: gas at rest where the effective gravity changes sign | isothermal v/c_s <= 1e-11; polytropic order >= 1.7; the same where T goes on changing while the potential turns (`lin`: v/c_s <= 1e-4, 0.18 without the cure); must move without a hydrostatic background; `wb_ext_keep` in its place: <= 1e-11 |
| `star_noscat` | `star_small` | `vet_scatter = false`, 4 cycles (needs `--star-exe`) | runs, no `CLEAN WARNING` |
| `rst_fail` | `shell_sp` | a restart file that cannot be written (read-only directory, file size limit) | the run stops with a FATAL |
| `dt_retry` | `shell_sp` | a forced step retry at cycle 4 with factor 1 (the step is repeated at the same dt) and with factor 0.5; the same redone as a failed step (`dt_retry_force_redo`): factor 1, and factor 0.5 on 1 vs 1 x 2 MeshBlocks (tile) with a restart just after the redo | factor 1: identical to the run without retry, also as a redo (the redo keeps the tolerance of any step); factor 0.5: runs on, one retry each; the redo converges (`CLEAN RETRY`), no `CLEAN WARNING`, layout and restart identical; a first step whose ray cut falls below the stored rays: as with all shells stored, restart identical |
| `dt_retry_rst` | `shell_sp`, `shell_cs` | lines with a stored light: cycle 4 fails twice in a row (dt/4, then x 1.5 a cycle), 10 cycles straight vs 5 + a restart from a file written under that cap, on 1 and 2 ranks (needs MPI) | identical, straight against restarted and 1 against 2 ranks; the old light's held stretches are not laid anew |
| `inf_reject` | `shell_sp` | `dbg_inf` = 4: one non-finite E in the first stage-1 write-back of cycle 4 | the stage is rejected and redone, no floor raises or books it; dE <= 1e-13 |
| `stall_retry` | `wave_cart` | a trapped wave in gas that keeps its density, steps of 4 crossing times of a cell: the passes diverge and the stall switch drops the gas Newton slope | the write-back closure of every solve that is kept <= 1e-3 (0.44 when such a solve passed for settled), twenty steps of 8 crossing times <= 1e-2 (0.25 when only its change of E was judged); stalls and retries >= 1 |
| `fast_end` | `shell_sp` | thin gas at rest around strong light, one step that ends with gas at \|v\|/c = 0.519, seen by no solve inside it | the step is taken again with a smaller dt before it is accepted (reason gas_speed) and ends below 1/2 (the run stopped) |
| `layout_tile` | `shell_sp` (16 x 16 lateral) | `<mesh>/layout_invariant_mode = tile`, `layout_tile = 8`, 8 cycles: 1 MeshBlock vs 1 x 2 MeshBlocks (along phi) and vs 2 x 2 (theta x phi, vacuum ray walls) | 1 x 2: identical (difference 0); 2 x 2: largest difference / largest value <= 1e-8 (see below); the 1 x 2 pair again with `dfloor_flux_limit` and `dfloor` just below the gas density (the limiter acts in every cell): identical, and its dE, dM, dLz <= 1e-13 |
| `hst_ranks` | `shell_sp`, `fofc_cs` | tile mode: one deck on 1, 2, 4 and 8 ranks with different MeshBlock splits; spherical polar also with the default `layout_tile` | history files identical byte for byte, dumps identical; no `CLEAN WARNING` |
| `x1_blocks_sp`, `x1_blocks_cs`, `x1_blocks_cart` | `shell_sp`, `shell_cs`; `rad_shadow`, `wave_cart` | 1, 2 and 4 (cs: 1 and 2) MeshBlocks along x1 (`layout_tile_x1`), ranks; sp, cs: restart, and an open top with the ray cut on; cart: an open shadow and a periodic wave | identical; FATAL: `vet_gd_band_ring` with 2 along x1 (cs), no `layout_tile_x1` (cart); no `CLEAN WARNING` |
| `layer_rays` | `rhse_cart` | rays through both interfaces of a `layer_f` 1:2:1 mesh, 4 ranks, 40 cycles straight vs 20 + restart | identical; no `CLEAN WARNING` |
| `layer_restart` | `shell_sp`, `shell_cs`, `rad_diffusion` | a coarser layer above a finer one (`layer_f` 1:2), moving gas, 8 cycles straight vs 4 + restart | identical; no `CLEAN WARNING` |
| `layer_spin` | `star_small` | the production BSG's layers (`layer_f` 2:1:2), 4 ranks, 10 cycles; restart 5 + 5 (needs `--star-exe`) | largest \|v_phi\| of the first coarse row <= 2 x that of the rows two cells away; restart identical; no `CLEAN WARNING` |
| `layout_cs` | `shell_cs` (16 x 16 per panel) | tile mode on the cubed sphere: an optically thin rotating shell, 8 cycles, one MeshBlock per panel vs 2 x 2; again with `closure_ray_min = 1` | identical; dE, dM, dLz <= 1e-13; no `CLEAN WARNING` |
| `fofc_layout_cs` | `fofc_cs` | hydro shell on the cubed sphere whose fluxes FOFC replaces (density floor, cfl 0.8), 8 cycles: one MeshBlock per panel vs 2 x 2, 2 along r and 2 x 2 x 2; restart and a forced dt_retry of the 2 x 2 run | identical; E, L_z drifts of the 2 x 2 run, M drift of a fast shell without the density floor <= 1e-13 |
| `order_time` | `deckD` | time step 1/128 to 1/2048 at a fixed grid, moving gas; successive-difference L1 of E, F_r, T | order of the pair 1/256, 1/512 >= 1.95 (E, F_r, T); the last pair, where single precision moves the order by 0.1, by its error: at most exact second order from the pair before + 10 % |
| `order_fref` | `rhse_cart`, `rhse_sp`, `rhse_cs` | the reference force (`wb_level`) and its work in a moving envelope, dt 0.004 to 0.001 on the three grids from one restart file | err_E bounded, E, T and v order >= 1.9 |
| `order_time_mixed`, `order_time_mid` | `deckD` | the same with scattering (`kappa_s` 0.2), and at 0.25 to 1 optical depths per cell (`kappa_s` 0.8), time step 1/32 to 1/512 | order of the last two pairs >= 1.9 (E, F_r; `_mixed` also T) |
| `order_time_start` | `deckD`, `wave_cart`, `rhse_cs` | gas that moves from the first step on: the first light is that of the gas at t = 0 | order >= 1.9 (E on the sphere, E and F of a smooth wave on the box, v_r on the cube) |
| `order_time_wave_cs` | `shell_cs` | a sound wave over the seams of the cube, one optical depth long, P_rad/P_gas 1: density, velocity, T, E and F in time | order >= 1.9 each |
| `order_time_w` | `deckD` | `order_time_mid` at 1/128 to 1/1024 with the weight of the kinetic share held at 0, 0.3 and 1 in every face, and natural between 0 and 1 | order >= 1.9 at every pair (E, F_r, T); each rung takes exactly 1/dt steps |
| `order_time_cells` | `deckD` | `order_time` on 64 x 16 x 16 cells, where many crossings of the lines are shorter than $c\,dt$: dt 1/256 against the same lines at 1/1024 with the old light held at every crossing | E, F_r within twice a full store's own error in time |
| `order_steady` | `deckD` | the time ladder with every run restarted from one shared start state | order >= 1.9 (E on the last two pairs, F_r on the last) |
| `start_given` | `rhse_cart`, `rhse_sp`, `rhse_cs` | `wb_level` from a fresh start without a steady start, the first step redone 3 times; 6 steps against 3 + 3 | 0 |
| `steady_dt` | `rhse_cart`, `rhse_sp`, `rhse_cs` | the steady start at two dt, a factor 8 apart: E, F, T, rho and the restart files (rays, face fluxes) at t = 0 | differences <= 1e-13 of the largest value |
| `order_steady_per` | `deckD` | `order_steady` with periodic theta walls, as the stars have them | order >= 1.9 at every pair (E, F_r, T) |
| `order_thin_shell` | `deckD` | periodic theta, 0.025 optical depths a cell, c dt / dr = 64, 32, 16, 8 from one settled state: gas that cools with the light, and (`_flux`) gas at a fixed temperature with a real flux through it | E: order >= 1.9, error within 10 % of the reference; `_flux`: F_r order >= 1.9, errors within a bound |
| `kinematic_visc` | `inputs/hydro/viscosity` | viscosity in kinematic gas (`rsolver = advect`), `<hydro>` and `<mhd>`: a velocity jump that spreads, against the error function at 64, 128, 256 cells; the same with a density jump moving at v_x = 1, the step halved three times (Cartesian only: viscosity has no curvilinear form) | order >= 1.9 in space and in time, v_x kept to 1e-12 |
| `order_star_column` | `star_small` | a star column with cell noise and the damping layer, lateral merging off, 8 steps at dt, dt/2, dt/4, dt/8 from one state: v_r, F_r, E, T in the layer (cells 4 - 7), in the star above it (16 - 47) and around the surface (from 150 to the last cell above the density floor, 178; reported only) (needs `--star-exe`) | order >= 1.9 at both pairs in the layer and in the star |
| `order_star_column_cs` | `star3d_cs_small` | the same on the cubed sphere (6 ranks), a seed of 1 % over the whole star, lateral groups 8, 4, 2 cells wide as one cell of the radiation solve (`merge_lat_one`) | order >= 1.9 at both pairs: E, T in the layer, v_r, F, E, T in the star, v_r above the change of the groups; over all halvings together (one alone scatters by .1): v_r and F in the layer, down to dt/16, and v_r at the wall; OPEN: E at the wall and in cells 12 - 14 |
| `order_thick`, `order_space_mid` | `deckD` | cells halved at a fixed time step: 10 / 5 / 2.5 optical depths per cell, and 1 / 0.5 / 0.25 | `order_thick` >= 1.9 (E, F_r, T); `order_space_mid` >= 1.0 |
| `order_mhd` | `mhd_wave` | the fast wave of `mhd_radwave_sc` (P_rad/P_gas 1, along x1, 32 cells) under `<mhd>`, time step T/64 ... T/512: x = 1e-6 (exchange stiffness z 2.9 ... 0.36; E at the solve tolerance, reported), and x = 100 (stiff) and x = 1 with Ohmic and ambipolar diffusion, explicit in the stages and (`_rkg`) by the Strang RKG super-steps around the step (full only) | order of the finest pair of v_x, B_t (and E of the stiff arms) >= 1.7; errors within 5 % of the reference |
| `order_stiff` | `wave_cart` | radiation-acoustic wave in the trapped regime (x = 100, P_rad/P_gas 1), time step T/64 ... T/512, tight solves (`TIGHT`: `newton_conv_max` 1e-12, `newton_tol` 1e-13, `solver_tol` 1e-14; full only) | order of the last two pairs >= 1.9; errors within 5 % of the reference |
| `acc_long_step` | `wave_cart` | `newton_acc` 1e-12 in a step that light crosses 135 times: the solves end | no warning |
| `order_space` | `wave_cart` | linear radiation-hydro wave, one period, N = 16 ... 128 cells with dt following the CFL | order of the finest pair >= 1.3 (E), 1.7 (v); errors within 5 % of the reference (full only) |
| `nlte_eps1e-1`, `nlte_eps1e-4` | `nlte_eps*` | two-level-atom non-LTE atmosphere (Jiang 2021, ApJS 253, 49, sec. 4.5): J vs the exact transport solution (`ref/nlte_exact_eps*.txt`) | L1 within 5 % of the reference value |
| `thermal_eq` | `thermal_eq` | uniform gas + radiation relaxing to equilibrium (Jiang 2021, sec. 4.1) vs the exact ODE | max relative error of E(t), T(t) <= bound |
| `mhd_equil` | `mhd_equil` | the relaxing uniform box with `<mhd>`, `eos = general` and a uniform field, every other `<mhd>` key at its default, 10 cycles; `merge_lat_rc` (hydro only) under `<mhd>`; `dfloor_flux_limit`, `floorcap_rho` + `dt_floor_courant` named | starts; gas + radiation energy and field <= 1e-13; 1 FATAL, 2 named runs; no `CLEAN WARNING` |
| `mhd_layout` | `mhd_noise` | `<mhd>` with FOFC, Ohmic and ambipolar diffusion and the GS07 EMF on the cubed sphere, a spherical-polar wedge and a Cartesian box, 8 cycles: 1 MeshBlock (per panel) vs 2 along x1 and 2 x 2; 2 MPI ranks and restart of the 2 x 2 run | layouts <= 1e-12 (cs 5e-5 without `cs_seam_emf_exchange`); ranks and restart identical; E, L_z (box: momentum) drifts and div B <= 1e-13; FOFC fired |
| `mhd_cs_metric` | `mhd_noise`, `fofc_cs` | `<mhd>` on the cubed sphere against the metric: the Alfven floor `valfven_max`, the first time step, 8 cycles with the pressure and density floors acting (also `<hydro>`) | rho and dt exact to 1e-12; the change of mass and energy = the floors' booked line to 1e-5; no `CLEAN WARNING` |
| `mhd_cs_turn` | `mhd_shell_cs` | `<mhd>` on the cubed sphere prefers no panel, no direction and no end of a panel edge: the closed shell with Ohmic and ambipolar diffusion and light, all of it about (1, 1, 0), 2 cycles, against itself after half a turn about that axis; GS07 with FOFC and without it (faces of zero mass flux), UCT with the shared seam and with each panel's own seam EMFs | density, energy, B^2 and E the same to 1e-9 (rounding of the light stored in single precision) |
| `mhd_wrap` | `mhd_noise` | `<mhd>` on a theta-periodic spherical-polar wedge (pi/2 +- 0.25): a turning shell with its field threading the wrap (`am_wb`), UCT EMF, 16 cycles; one MeshBlock along x2 with `<mhd>/wrap_check`, then 2 x 2 MeshBlocks on 1 vs 2 ranks and a restart (8 + 8) | the wrap's two sides' x2 fluxes and face EMFs identical; ranks and restart identical; dE, dM, dLz, div B <= 1e-13 |
| `mhd_vet` | `mhd_shell_cs`, `mhd_shell_sp`, `mhd_box` | `<mhd>` + `<rad_vet>` with Ohmic and ambipolar diffusion and FOFC, 8 cycles: closed shells and a periodic box; a second layout, 2 MPI ranks, restart, a forced dt_retry with factor 1 (full only) | layouts <= 1e-12, ranks / restart / retry identical; E <= 1e-12, M, L_z, div B <= 1e-13; no `CLEAN WARNING` |
| `mhd_rkg` | `mhd_shell_cs`, `mhd_shell_sp`, `mhd_box` | `mhd_vet` with the Ohmic and ambipolar terms by the Strang RKG super-steps (`use_rkg_sts`, `rkg_strang`) around the radiation stages (full only) | as `mhd_vet` |
| `mhd_joule` | `mhd_wave`, `mhd_shell_sp`, `mhd_shell_cs` | a strong field that decays by Ohmic and ambipolar diffusion in Strang RKG super-steps, in gas that absorbs (optical depth about 1), time step T/16, T/32, T/64, and once without diffusion (full only). Box: a force-free helix, whose exact solution is an exponential and two ordinary equations (`joule_exact`); shells: against the same shell with the diffusion in the step's own stages at T/256, to T/2 | errors and orders of E and \|B\| against those; gas + magnetic + radiation energy to round-off; the light gains energy from the diffusion's heat; the box's gas stays at rest; no `CLEAN WARNING`. Orders >= 1.7; box at T/64: E 1e-5, \|B\| 1e-6; energy 1e-12; speed 1e-10 |
| `mhd_geneos` | `mhd_shell_cs`, `mhd_shell_sp`, `mhd_box` | `mhd_vet` with `eos = general` and the ionizing table (`general_eos = table`), absorption on (full only) | as `mhd_vet` |
| `mhd_radwave_sc` | `mhd_wave` | linear waves of gas, field and radiation along x1: trapped fast (P_rad/P_gas 1, x = 100), Alfven (x = 1), thin-ish fast and slow (P_rad/P_gas 10, x = 0.01), 32 and 64 cells, against the Eddington eigenmode (full only) | phase speed error <= 2e-3, damping error <= 1e-3 per radian at 64 cells (measured 2.1e-4 ... 9.7e-4, 5.8e-5 ... 4.9e-4); no `CLEAN WARNING` |
| `mhd_wb` | `mhd_rhse_sp`, `mhd_rhse_cs`, `mhd_rhse_ct` | `wb_sp` / `wb_cs` under `<mhd>` and on Cartesian: no field, force-free field, `eos = general`; Cartesian `wellbalance_dynamic` (`wb_dirs = all`, `wb_level`); a strong monopole (its J x B truncation is not withheld); restart (full only) | v / c_s <= 5e-8, monopole 0.1 <= 2e-5; restart identical |
| `wb_sp`, `wb_cs` | `rhse_sp`, `rhse_cs` | grey scattering envelope in hydrostatic and radiative equilibrium (spherical polar 2-D, cubed sphere); `lvl`: `wellbalance_dynamic` with `force_reference = wb_level` (x1 shells, 4 MeshBlocks along x1; sp with reflecting theta walls) to t = 1 (sp) / 0.5 (cs) on 4 ranks, and 6 cycles 1 vs 4 ranks, a restart from cycle 3, a forced dt_retry at cycle 3 | max over the run of max \|v\| / c_s <= 1e-8; `lvl`: max v / c_s <= 3e-4 (sp) / 1e-3 (cs), ranks / restart / retry maxdiff 0 |
| `shell_force_cs` | `shell_cs` | the opaque shell (`kappa_s = 300`) at rest and spherically symmetric, 8 cycles: the radiation pushes the gas along r alone, the same in every cell of a shell (`flux_balance_lat`; `wb_cs` withholds the static force and cannot see this) | rms lateral / rms radial velocity and rms of the radial velocity about its shell mean / rms radial velocity: lat <= 3e-4, rad <= 2e-4 (6e-5 and 6e-5; 2.4e-3 and 6.4e-4 without the key) |
| `seam_flux_cs` | `shell_cs` | gas at rest that only glows, 1 deep, brighter in one place than in another (`E = 1 + 0.3 P_3` about a vertex), 16 x 16 cells a panel, 12 cycles: the cells' tangential flux against the lines' own, at the panels' edges and inside | rms difference over the rms flux at the edges <= 0.1 (0.078; 0.136 without the lateral stress at a seam face), over that inside <= 1.35 (1.16; 2.0) |
| `rot_equil_cs` | `shell_cs` | uniform opaque shell in equilibrium, one cycle with and without solid-body rotation | the rotation changes E by <= 1.2e-2 |
| `init_flux_cs` | `shell_cs` | the moving equilibrium F = (4/3) v E of a solid-body rotation, one cycle, 0.02 optical depths across the shell and opaque | F changes by <= 3e-2, 4e-2 (opaque) of its largest value |
| `thin_share_moving` | `rad_advect_uniform`, `shell_cs` | uniform light at rest with opaque moving gas, thin share 1/2 everywhere (slab, cubed sphere rotating about x) | F is that of thin share 1 (the rays' own) to <= 1e-6 (slab), 1e-3 (cubed sphere) of its largest value; no CLEAN WARNING |
| `bath_uniform` | `bath_uniform` | a uniform field between two baths of the same E (Marshak x1 faces), 4 cycles, full sphere on spherical polar and cubed sphere: the moment solve's incoming flux is the lines' own half-range sum | max abs(E - 1) over every cycle `de_sp`, `de_cs` <= 1e-12 |
| `ray_foot_layers` | `shell_sp`, `bath_uniform` | the lines on a wedge with `layer_f` 2:1:2: the closed shell 4 cycles on 1 and 4 ranks, restart on 4; a uniform field between two baths | max abs(E - 1) <= 1e-12, ranks and restart bitwise, no CLEAN WARNING |
| `ray_foot_cut` | `shell_sp` | a ray cut that moves inward and outward, on a thin wedge with one MeshBlock along x1 and on layers 2:1:2, 2 cycles on 1 and 4 ranks | ranks bitwise, the cuts as pinned, no CLEAN WARNING |
| `ray_cut_start` | `shell_sp` | long characteristics that start at the ray cut in cells whose S jumps to the next, clipped corners included, 1 cycle | no crossing with negative mean light, no cell with J <= 0; the cut goes from shell 8 to 12. Cells of 4.8 optical depths (`kappa_s` 15.5; 16 until 12-27): 16 is the cut's own threshold of 5, where 0.1 % decides between 12 and 13. The change is commit f616576d8, whose subject still says TRIAL: it was accepted with the merge of 12-27 |
| `ray_retry` | `bath_uniform` | long characteristics: a cycle that fails twice at its end while the ray cut moves; what is left of a discarded attempt's light NaN, 2 ranks, a restart behind it; a failed stage 1 tried again at the same dt | bitwise |
| `lc_room` | `bath_uniform` | long characteristics: 8 steps, the lines made anew at every move of the ray cut, turning gas, stored and static light, 1, 2 and 4 ranks; NaN in the memory that the ranks' exchanges share whenever one is done with it | bitwise |
| `order_ray_cut` | `bath_uniform` | a front into opaque gas, a spherical-polar wedge and the whole cubed sphere, drives the ray cut down; the same time in 16, 32 and 64 steps | E second order in time (>= 1.9) in every shell the cut walked through |
| `ray_cut_restart` | `bath_uniform` | a ray cut that falls to shell 0 in the first step, walks down, and rises at once, on an opaque wedge; the last two on 4 MeshBlocks along x1; a restart across each (drop and walk: 1 rank to 2) | bitwise; the drop's store re-made from shell 22 to 0, at least 2 moves down |
| `radwave` | `wave_cart` (80 x 4, x on 64 cells) | linear radiation-acoustic wave (amplitude 1e-3, at 1e-6 the thin wave ends below the solver tolerance; the exact eigenmode, 2 periods, cfl 0.3) at P_rad/P_gas, x = (10, 0.01), (100, 0.1), (10, 1), (1, 100), x = tau_cell c_eq / c the grid-scale trapping parameter; `mid_phase` is 3.17e-3 at N = 64 (bound 3e-3; 1.32e-3 at 80), and the thin phase error of 2e-5 that N = 64 used to show was a cancellation of time and space errors (1.1e-3 at cfl 0.15); phase speed and damping of a k = 1 fit vs the analytic root (`vett.radwave_root`, the complete relation: with the radiation's inertia and the rays' viscosity and time delay, which change the phase speed here by at most 2e-4); the x = 0.01 case also without `hydro/rad_signal_speed_diff`, x = 0.1 and 1 also with `hydro/rad_signal_speed_phase` (full only, ~1 min) | phase speed within 3e-3, damping within 5e-3 per radian, no growth; dt gain of the diff key within 2 % of 2.77; the phase key's dt >= the diff key's (2.15 at x = 0.1, 1 at x = 1) |
| `wedge_sym` | `shell_sp` | the shell at rest, spherically symmetric, 8 cycles, on wedges 20, 7.3 and 3.7 deg wide in phi: fphi = \|Σ F_phi\| / Σ \|F_r\|; the 20 deg shell made theta-periodic: fth = \|Σ F_theta\| / Σ \|F_r\|; the theta-periodic 30 deg wedge with tight solves: fth_rot | fphi, fth, fth_rot <= 1e-8 (fth_rot 3e-8 with the lines in floats); gross, all sideways flux over the outward: <= 2e-5 |
| `lat_force` | `shell_sp` | static opaque scattering gas on 8 x 16 x 16 cells, E ~ 1 + 0.3 cos along theta or phi, every other cell along it 3 or 10 times as dense, 1 cycle | gas momentum = rho kappa F/c dt within 1 % in every cell where F > 0.3 max F (`mean`: off by up to 1.0 and 4.5) |
| `lat_dark` | `shell_sp` | gas at T = 1, every 16th of 32 cells along theta or phi 30, 100, 300, 2000 times as dense (about 0.3, 1, 3, 20 deep), thin dark gas between, 6 cycles | the flux out of the dense cells against the exact one (long characteristics, `ref/lat_dark_exact.json`) within 43, 49, 58 and 39 %: a **known limit**, it is too low (measured 41, 46, 55, 37; with `ray_walk` 23, 27, 31, 32) |
| `lat_force_cs` | `shell_cs` | the same on the cubed sphere, 8 x 48 x 48 cells a panel, steps of 1, 3 and 10 along xi or eta of each panel in rows 3 cells wide, 1 cycle; F and the energy flux averaged over 3 x 3 cells | dense cells: the force's flux = the energy flux across the steps within 2 % inside the panels, 7, 8.8 and 10.6 % at the seams (`split`: 34-45 and 22-53 %) |
| `ray_start` | `star_small` | lines that start a step without stored light must give the steady light of the present state: restarts from a run with steady light, with another angle and another ray cut; what no build has made is NaN (needs `--star-exe`) | bitwise against the plain start; ranks and retry bitwise; every value finite |
| `lc_numbers` | none | the lines' time term for light and depths of every size, 0 and numbers below the smallest full float included | no combination without a number |
| `closure_m1_*`, `closure_fld_*`: `num`, `at_rest`, `pulse`, `shock`, `end`, `cs`, `rst_sp`, `rst_cs`, `rst_box` | those of the parts | the two closures for comparison: `num` their identities (half ranges against flux and tensor, one frame against another, the limiter's two forms), the oblique case of `moving_drag`, and a key of the rays named with them; `at_rest` light at rest in gas at .1 c; `pulse` as `advect_pulse`; `shock` as `radshock`; `end` opaque gas that crosses the two $x_1$ ends, each beside a bath in balance with it, .1 and .9 cells a step, on a wedge, the cubed sphere and a box; `cs` as `conservation_cs`; `rst_*` a restart file written in the middle of a run on the sphere, the cubed sphere and a box, and the run continued from it, on 1 and 4 ranks | identities 1e-12; the others as the tests they repeat, the shock within 1 %; at the ends E within 45 %, v within 3e-6; the continued runs bitwise; the key stops the run |
| `lc_store` | `deckD` | moving gas on 4 ranks against 1 where a batch's light takes less memory than the cells that go between the ranks | bitwise |
| `lc_leaves`, `lc_own`, `lc_own_cs` | `geo_objects` | sums over the lines in named leaves (`ray_lc_leaves`) on 1, 2 and 4 ranks and across restarts; one leaf a rank (0, the default) on 1 to 12 ranks | named leaves: bitwise; default: bitwise on the same number of ranks, else <= 1e-8 |
| `lc_ranks_sp`, `lc_ranks_cs` | `geo_objects` | 6 and 12 ranks, no power of two, with 16 leaves against 1 rank | bitwise |
| `lc_edge_sp` | `geo_objects` | light whose place in memory passes 2^32 numbers (~40 GB of GPU memory; not in `--quick`) | bitwise |
| `conservation_lean` | `shell_sp` | rotating gas and a pulse of radiation on an open wedge and on the full sphere: the radial momentum and L_z ledgers per step | every step's books close to 1e-12 |
| `ray_mirror` | `shell_sp` | the shell at rest with a start symmetric about the middles of theta and phi, uniform and with every other theta row 10 times as dense, 15 x 15 and 15 x 16 lateral cells, 1 cycle | the rays' tensor and the gas momentum of mirror images differ by <= 1e-11 (phi only with 16 cells: an odd count leaves 1e-5, two wall directions equally near) |
| `large_step` | `shell_sp` | the closed rotating scattering shell of `conservation_sp` at c dt/dx ~ 200 to t = 60, 32 x 8 x 8 cells: the momentum a face flux gives the gas over one long step | kinetic energy of v_r `KE_r` within 10 % of 8.0e-4 (the value of 4 x finer radial cells and of half the step), `rho_min` >= 75 (start 100; 88 to 96 there), energy change of the gas `dEgas` <= 7e-4 (3.2e-4 measured) |
| `floor_pay` | `shell_sp` | `hydro/eos = general`, `tfloor` just above the gas temperature (the floor acts in most cells every cycle), `floor_pay = rad_column`, `floor_pay_skip`, `dfloor_flux_limit`, `floor_audit = 1`, 40 cycles: total-energy drift from t = 0; then 16 cycles with `floor_from_ekin = true` and `vceil = 1.2e-2`: energy, mass and L_z drift | dE <= 1e-13; floor energy paid > 0, unpaid 0; ekin dE, dM, dLz <= 1e-13; no `CLEAN WARNING` |
| `star_smoke` | `star_small` | a small blue supergiant of our own (`bsg_ic.txt`, `bsg_profile.txt`) on 256 x 8 x 8 cells with the production scheme keys and the BSG tables, `advect_face = mean`, 20 cycles, ~15 s (needs `--star-exe`, a `-D PROBLEM=star_vet` binary) | every history column of `STAR_COLS` within 2e-4 of the stored history `ref/star_smoke.*.hst` (relative to its maximum) from cycle 9 on (cycles 3-8 measure the start-up; printed, not judged); the two files are in git (`.gitignore` excepts them): re-record both by copying `bsg3d.{user,hydro}.hst` of the run when the scheme is meant to change; no `CLEAN WARNING` |
| `star_walk` | `star_small` | `star_smoke`'s run from cycle 9 on against the history that an exact walk along every line gave (needs `--star-exe`) | E, mass 1e-3; luminosities 0.02 deep, 0.2 at the top; kinetic energies 0.05 |
| `star_patch` | `star_small` | the star with its deep layers in patches (a pattern of 30 %) under about 80 opaque shells: the shells' mean flux and E against the finest set of lines (`ref/star_patch.npz`; needs `--star-exe`) | deep 5e-3; photosphere F 1e-2, E 5e-2 |
| `open_end_sp` | `bath_uniform` | a scattering shell draining through two open x1 faces, end cells 1.5 to 2.4 deep, long characteristics, against exact 1-D light: the end cells' $E$ and cell flux | 0.5 %, 3 % |
| `end_moving` | `bath_uniform` | open x1 ends of moving gas: a scattering slab 4 deep whose gas moves at $v/c$ = .005 (a wedge, also at -.005, the cubed sphere, a box), a bath at the low end, against exact transport: $E$ of any cell, the flux at both ends | 1 %, 0.5 % |
| `end_moving_x2` | `rad_diffusion` | open x2 ends of moving gas in a box: an absorbing slab 4 deep at one temperature whose gas moves at $v/c$ = $\pm$.005 along x2: the light that leaves, its part odd in $v$, against exact transport | 15 % |
| `wall_moving` | `bath_uniform` | gas that crosses a wall with an imposed flux: a scattering slab 40 deep whose gas moves at $v/c$ = .005 (a wedge, also at -.005, the cubed sphere, a box), steady: the first cell's own flux against the mean of its faces' | 3 % |
| `lit_wall` | `bath_uniform` | a bath under a scattering slab 40 deep in 16 cells, the far end dark, on a wedge and the cubed sphere, against the exact slab: flux, $1 - E$ of the first cell, $E$ of the last | 0.3 %, 3 %, 3 % |
| `lc_edges` | `geo` | long characteristics at 45 degrees through the edges of a Cartesian box's cells (20, 28, 44 azimuths; crossings of length 0), a glowing sphere, old light held in stretches and at every crossing: $E$, $F$ finite; $E$ after 3.3 light crossings against static lines | finite; 3e-5 |
| `lc_equator` | `bath_uniform` | long characteristics on a wedge whose theta limits have 10 digits (the equator's face 4.5e-11 off it) against the same with all digits, 5 cycles: $E$, $F_r$ of any cell | 1e-6 |
| `star_dilution` | `bath_uniform` | long characteristics: a star's light (bath 1 at r = 1) through empty space to r = 8 in 250 shells, 3 steps, a spherical-polar wedge and the whole cubed sphere | E by shell within 1e-3 of the exact dilution, K_rr/J within 1e-4 (rms) |
| `star_stop` | `star_small` | `newton_conv_max` at its default against 1e-10: the worst cell's $E$ in cycles 6-10 agrees to 5e-4 (a solve must not stop on the change ratio of its first two passes) |
| `star_wave` | `star_small` | the same star started with one smooth wave instead of cell noise, `advect_face = hydro`, 40 steps of 164 s (needs `--star-exe`) | rms distance over time to the answer of 1024 x 32 x 32 cells (`ref/star_wave.txt`): L_bot <= 1e-2 (8.8e-3; `mean` 0.21; 2.5e-3 at twice the cells), L_mid <= 1e-3 (9.5e-4; 1.9e-4 at twice the cells), L_intE <= 1e-3 wanted, 1.53e-3 now (1.45e-3; 3.0e-4 at twice the cells); in the gravity of 0.99 M, so that the gas at the bottom moves; no `CLEAN WARNING` |
| `x1_blocks_star` | `star_small` | 2 MeshBlocks along x1 vs 1 (`layout_tile_x1 = 64`, the drive's ledger and live gravity on), 4 cycles; 2 along x1 on 2 ranks; 2 cycles + restart to 4 (needs `--star-exe`) | dumps, histories and the drive log identical; no CLEAN WARNING |
| `layer_limits` | `rhse_sp` | the positivity limiters `WbFct` and `Time2FaceFct` on 50 draws of random face energy fluxes (`vet_test = limiter`), 3-D, `layer_f` 2:1:2 and 1:2:1: no cell below its floor, also at the 1:2 interfaces, energy exact, 4 ranks vs 1 bitwise |
| `flux_cone` | `star_small` | a random density factor 0.5 .. 1.5 in every cell, 3 cycles, one stored-state cell at F_3 = 2 c E in cycle 2 (`dbg_cone_state`; the cut's L_z goes to the L_z ledger): \|F\| <= c E in every cell of every dump, the cone at work (cell-solves cut >= 1), no CLEAN WARNING |
| `profile_seed` | `star_small` | `star_ic_profile` with `star_seed` = 1e-3 in the `n2` band and no noise of its own, against no seed at t = 0, below optical depth 1000 (`star_tau_int`: the iron layer only): the gas energy changes in the band only, rho nowhere; the growth rates in the log are smooth in l (`dip`) and proven the fastest (`unproven`); 4 ranks vs 1 |
| `state_reject` | `star_small` | `flux_cone`'s star with a solve made to fail once (`time/dt_retry_force_cycle` with `dt_retry_force_stage`, `dt_retry_force_be`): a failed stage 1 and a failed stage 2 are redone by backward Euler, on 1 and 2 ranks, bitwise the same redo (but for the printed `Lz_rflx` of that step) |
| `star_cs_ring` | `inputs/stars/star3d_cs` | the production RSG deck at 274 x 16 x 16 cells per panel (general EOS, fofc), without the start-up relaxation: 2 cycles on 6 ranks, restart to 3 on 6 and 3 ranks; a stale read in the scratch that lies over the rays' intensities (`mem_arena`) changes with the blocks per rank (needs `--star-exe` and MPI; full only; its runs set `GPU_MAX_HW_QUEUES=2`, which HIP needs with more than 2 ranks per GPU) | the two ends bitwise, no CLEAN WARNING |
| `star_conv_start` | `inputs/stars/star3d_cs_small` | the balanced start (`star_ic_equil`) of a star with a frozen convective flux: the RSG at 274 x 16 x 16 cells per panel, no steps, ~1-2 min (needs `--star-exe`; full only) | net push of every cell and face 1e-9 g, L of every face = L_in to 1e-9, no CLEAN WARNING |
| `wb_ref_cell` | `star_small` | the stars' reference force only shares the weight between the hydro (`Phi_eff`) and the radiation (`a_ref`): two starts with the same cells whose reference column drops its opacity x 0.01 at a tenth or at four tenths of a cell above that cell's centre, 2 steps, the cell just above `wb_rmax` (`out`) or inside the well-balanced window (`in`) (needs `--star-exe`) | largest difference of v_r over g t <= 1e-6 (0; 0.15 and 0.11 with `Phi_eff` from the integral of kappa F/c inside the cell) |
| `wb_star` | `star_small` | the stars' well-balance mode (dynamic, `wb_x1`, `force_reference = wb_level`) on the unseeded BSG column, 20 cycles, largest v/c_s: the start from the profile in the gravity of 0.99 M (`prof`), the same with `merge_lat_mom = rigid`, and the column of `star_ic_file` with `star_gm_column`, `star_ic_balance` and 6 `star_ic_equil` rounds (`eq`; no march may stop, residual at r < 2.4e12 <= 5e-2 g) (needs `--star-exe`) | lateral velocity at r < 3.2e12 cm <= 1e-7 (3e-12; rigid 4.8e-4, must be >= 1e-6); radial velocity at r < 2.4e12 cm <= 1e-3 in the balanced column (1.4e-5), and >= 1e-3 in `prof` (5.3e-3), which is 1 % of g out of balance; no `CLEAN WARNING` |
| `mlt_carried` | `star_small` | `problem/mlt_closure = adaptive`: the convective luminosity that the closure takes off, in the restart file after 12 steps of a strongly seeded BSG column, against that of the double dump of the same state (needs `--star-exe`) | heat carried beside the mean motion of the mass to 1e-10; about the volume mean of v_r it is 6 % off |
| `mlt_time` | `star_small` | `problem/mlt_src_time`: the BSG column with F_MLT/F = 0.1 at the inner wall, ramped off by a cosine; the energy the solves add (`star_drive_ledger` [19], `P_esrc`) against the exact integral of the ramp at 4, 8, 16 steps, for `stage` and `start` (needs `--star-exe`) | order of the finest pair: `stage` >= 1.7 (2.81), `start` <= 1.3 (0.98: what the test detects); no `CLEAN WARNING` |
| `dfl_cs_mhd` | `shell_cs` | `dfloor_flux_limit` on the cubed sphere: a tilted rigid rotation of cold gas at the density floor under `<mhd>` without a field against `<hydro>` (first-order LLF), one cycle; dmB: limited - unlimited with an azimuthal field against the same of `<hydro>`; cs_*: 8 cycles of it with HLLD, 16^2 cells per panel: E, M, L_z, div B, 1 against 2 x 2 MeshBlocks per panel, 2 ranks, restart, forced retry | dm, dmB <= 1.5e-4 (3.0e-4, 2.7e-4 with u^n taken for the face's s u^n); cs_dE, dM, dLz, divb <= 1e-13, layout <= 1e-12; ranks, restart, retry 0 |
| `ceiling_metric` | `shell_sp`, `shell_cs` | the rotating shells (`gas_rot = 0.3`, `gas_vr = 0.2`, r 1-3), `hydro/eos = general`, `floor_from_ekin = true`, `vceil = 0.5` (below \|v\| in 1408 / 2928 cells) against the same run without the ceiling, cell by cell at t = 0 (cs: the velocity rebuilt from the contravariant v^a on the unit tangents, \|V\| the metric norm): v_phi kept (L_z), \|V\| = max(vceil, \|v_phi\|) where capped, else unchanged, v_theta 0, the radial part scaled in [0, 1]. A ceiling on Σ v_a² of mixed components or a split along the covariant phi component fails it on cs (dvphi 0.31). The cell-level C++ test `unit/ceiling_cell.cpp` (build line in its header) checks the same, the tfloor payment and the heat = metric KE change, at corner and ghost-extended points of all six panels, on sp, Cartesian and cs | dvphi, dcap, vtheta <= 1e-13; scale_ok |
| `mhd_floors` | `shell_sp`, `shell_cs`, `wave_cart` | `ceiling_metric` and `floor_pay` with the deck's `<hydro>` block read as `<mhd>`: the first without a field, the second with one (beta = 800 where it is strongest: the floor acts in many cells). One inversion serves both fluids, on E less \|B\|^2/2 | the limits of those two tests, dE now with the magnetic energy; `given`, what the floors took from the gas and gave to the light, 1e-13 |
| `floor_momentum` | `wave_cart` (8^3), `shell_sp`, `shell_cs` | the momentum ledger of the inversions' floors (`CLEAN FLOORMOM`): periodic box of sound waves (amplitude 0.2, negligible radiation) with `floor_from_ekin`, with `vceil` and with both, and with the energy exchange (`exch_ratio`), per cycle \|P(n+1) - P(n) - ledger\| / Σ\|p_gas\|; the t = 0 inversion of the rotating expanding shells against the dumps' p_r; restart, forced dt_retry, 1 vs 2 MeshBlocks | box and shells <= 1e-12; momentum removed in the box >= 1e-6; the same lines; no `CLEAN WARNING` |
| `key_fatal` | `shell_sp`, `mhd_noise`, `wave_cart`, `mhd_rhse_ct` | keys the code would ignore, 2 cycles: `hydro/reconstruct = ppm4` and `mhd/reconstruct = wenoz` on spherical polar, `mhd/reconstruct = ppm4` with `wb_dirs = all` (Cartesian), `ix2_bc = polar` without `use_polar_boundary`, `use_polar_boundary` on a Cartesian mesh, `hydro/wb_rho` without `wellbalance_dynamic`, `mhd/fofc_rsolver = hlle` without `fofc`, `mhd/polar_emf_diss` without a polar boundary, `time/dt_retry_views = all` on the cubed sphere (`shell_cs`), a removed key named (`face_closure`, `face_average`; `lz_return` at another value than `none`), `face_donor_both` without `face_surface`, a removed value (`closure_one = early`, `bath_uniform`); `reconstruct = plm` named vs not named | each stops with its FATAL; the pair identical (difference 0) |
| `cmdline_keys` | `shell_sp` | a fresh run whose command line names keys its deck does not | a key the code reads is taken (NOTE, same history as in the deck); a misspelt key or block stops the run with code 1 |
| `restart_keys` | `shell_sp` | a restart file storing `rad_vet/solver_tol = 5e-11` (default 1e-10), restarted with a `-i` deck that does not name it, one that does, and without a deck | one `CLEAN WARNING restart:` line with key, stored value and default; none when named; dumps identical to the restart without a deck; the file with `clean_retry_budget = 0` added (a removed key, as files of older codes store it): FATAL, also with a deck naming it |
| `momentum_box` | `wave_cart` (8^3, periodic 3-D) | total linear momentum, gas (`hydro_u`) + radiation (face momenta of `vet_face` / c^2), every cycle for 8 cycles; radiation wave along the xyz diagonal, amplitude 1e-3, `radwave_eig = false`, `nghost = 3`, tile 8: `dP_cyc` = largest component of \|P - P_0\| / Σ\|p_gas\| per cycle, `dP_max` its maximum (quick and full, ~10 s) | **a report, not a criterion**: passes when the run completes, the numbers are finite and there is no `CLEAN WARNING` |
| `p_ledger` | `wave_cart` (8^3, periodic 3-D), `shell_sp`, `shell_cs` | `hydro/p_ledger` (`CLEAN PLEDGER`): per step \|END\| / Σ V\|p\| of the Cartesian (box, amplitude 1e-3 and 0.1) and radial (shells) momentum ledger and every class's \|x\| dt / Σ V\|p\|; the shell_sp dumps and old history columns with and without the ledger | END and the classes that are no physical source (ntel, flr, mrg, gap; rad on the box) <= 1e-13; the cone cut and fwb residual booked: cut >= 1e-3 and fwb >= 1e-7 / 1e-3 of the gross sum in the violent box / on shell_sp; 8 cycles; `Pr_*` columns present; bitwise 0; the ledger lines restart bitwise (4 + 4 against 8); no `CLEAN WARNING` |

### IDORT literature tests

The literature tests of the IDORT paper (Ma et al. 2025, sec. 4.1) and Jiang (2021, ApJS 253,
49) with the production keys, each against an exact or semi-analytic solution (decks
`idort_*`; the two-level-atom atmospheres are `nlte_eps1e-1` and `nlte_eps1e-4` above, the
fast-relaxation thermal equilibrium is `thermal_eq`). L1 is sum |q - q_exact| / sum |q_exact|.

| test | deck | what | criterion |
|---|---|---|---|
| `idort_beams` | `idort_beams` | two beams, 4 cells wide, crossing in vacuum at +-45 deg (256 x 64, x2 periodic): E vs the exact straight beams (cell averages); `lum_top` the energy of the row 3 cells below x1max vs exact; `flux_err` the x1 energy flux (`vet_phi1`) through every row vs the injected flux; `F_nocone` the largest face momentum \|F\|/(c E_max) without `flux_cone` | L1 within 5 % of 0.062 (a regression reference: each line carries its own strip of the bottom face, whose geometry alone gives 0.064 at these cells; exact cell means would give 0), `lum_top` 1 +- 0.005; `flux_err` <= 1e-5, `F_nocone` <= 1 |
| `idort_beams_mb` | `idort_beams` | the beams on 4 MeshBlocks vs 1: along x2 in tile mode (`layout_tile = 16`), along x1 in block mode with `layout_tile_x1 = 64` in both | identical (both) |
| `layer_beams` | `idort_beams` | the beams through layers of 2:1:2 (edges at x1 = -1, 1), entering 2 coarse cells wide: E of each layer's own cells vs the exact straight beams; `row_E`, `row_F` each x1 row's mean E and `vet_phi1` vs their exact values | L1 <= 0.05, `row_E`, `row_F` <= 1e-5 (proposed) |
| `idort_shadow`, `idort_shadow_gl` | `idort_shadow*` | two beams at +-15 deg past an opaque ellipse (128 x 64; two decks): E vs the exact attenuated beams | L1 <= 0.01 |
| `idort_cylinder` | `idort_cylinder` | homogeneous emitting cylinder (rho kappa = 10, a T^4 = 1) in vacuum, 128 x 128, with 32 x 256 lines, finer than a star's: E, the energy flux (`vet_phi1`, `2`, `F_out`) and the face momentum (`vet_f1`, `2`, `FH_out`) in 400 cells outside vs the exact light of the test's own cells (`ref/idort_cylinder_cells.npz`); E inside along y = 0 vs the same light averaged over each cell; `_dflt`: at the default lines, reported only | outside <= 0.0125 each; E inside <= 1.55e-3 (what an earlier method with 512 directions missed) |
| `lc_dark` | `idort_cylinder` | long characteristics: a hot opaque cylinder (E 1e4) switched on in dark gas (E 1e-12), ten steps of 0.05 of light's way, from the local start | no cell whose own light of a step comes out <= 0, no step tried again; E beyond r = 3 <= 1e-7 of the body's |
| `lc_dark_lay` | `idort_cylinder` | `lc_dark` with c dt = 8 cells; from a restart in the middle on, the old light's stretches become one crossing long, and twice as long (`ray_lc_hold` 0, 2), with `ray_lc_past` 0, 1 and 3 | one crossing: the first step after is the same to float round-off (E to 1e-6); twice as long: it changes by less than the stretches themselves cost; no light <= 0, none lost |
| `idort_thermal_eq2` | `idort_thermal_eq2` | hot gas cooling into radiation (Jiang 2021 sec. 4.1), dt = 5 to 1e5 relaxation times: T(t) vs the exact ODE | max error within 5 % of 2.0e-3; total-energy drift <= 1e-13 |
| `line_uniform` | `idort_thermal_eq2` | `closure_line_limit` in the same box over its first 10 steps (E from 1 to 146): each cell has its own share of the line, set by round-off, and E must stay uniform | max |E/<E> - 1| <= 1e-8 (ten times `newton_conv_max`), mean share within 0.05 ... 0.95 |
| `x1_ends` | `x1_ends` | a hot opaque body in an empty box periodic in x1 and x2, c dt = 1 box, 6 steps: light goes round the box many times. Body and box are their own mirror image in x2, so E and the lines' J must be too, down to the round-off of the lines' floats; light that enters before its rounds have settled is not | mirror_E, mirror_J <= 6e-7 with float rays (ten roundings; 6.3e-8 and 3.3e-8 measured), <= 1e-8 with double rays; no warning. Whole walks up to 64 a build, not settled, gave mirror_E 2.3e-4 |

`idort_shadow` and `idort_shadow_gl` are in `--quick`; the eight take about 45 s with
`--jobs 8`. The beams and shadow exact fields are computed in `run_tests.py`; the cylinder's
(`ref/idort_cylinder_exact.npz`, x > 0 on the 128-cell grid) is the transport integral over 64
Gauss polar angles x 4096 azimuths and the cylinder's periodic images. Notes:
- **Beams.** The 4-cell beams stay straight, at their angle, and carry the exact energy
  (`lum_top` 1). L1 is a regression reference: 0.062. Each line carries the light of its
  own strip of the bottom face; the strips' geometry alone gives an L1 of 0.064 at these cells
  and 0.032 at half their size, the lines' angle does not change it, and exact cell means would
  give 0. The energy flux through every row equals the injected flux to 8e-7 (`flux_err`).
- **Cylinder.** The reference is the exact light of the cells that make the cylinder in this
  test, which is 1.3 % brighter outside than that of the round disc. At the test's 32 x 256 lines
  E, the energy flux and the face momentum are within 1.25 % of it; `_dflt` shows what the default
  lines give.
- **Shocks.** The L1 values are within 3 % of the method paper's bench table, which
  ran an earlier ESDIRK tableau (Mach 2 and 5); the shock stays at the semi-analytic position (no shift
  needed).

### Classic radiation tests

The classic grey radiation tests (group `radiation`; decks `decks/rad_*.athinput`, ported from
the former `inputs/tests/rad_vet_*` decks, removed because they used the explicit transport, to
the production scheme: `transport = implicit`, the lines' closure, the key block of the
other Cartesian decks, Marshak radiation faces).

| test | deck | what | criterion |
|---|---|---|---|
| `radshock`, `radshock_m5` | `rad_radshock_m2`, `rad_radshock_m5` | Lowrie & Edwards (2008, Shock Waves 18, 129) steady radiative shock, Mach 2 (subcritical) and 5 (supercritical), 256 cells, 2e-10 s from the semi-analytic profile, with the closure from the lines: L1 of rho, v, T_gas, T_rad | every L1 <= 1-2 %; L1 of rho, T_rad within 5 % of the reference (0.44 %, 1.1 %; Mach 5: 0.39 %, 0.74 %); E > 0 |
| `diffusion` | `rad_diffusion` | Gaussian pulse in a static pure scatterer at tau_cell = 1, 10, 1e3, 1e5 and in 2-D (64^2, tau_cell 1e3): variance growth vs 2 D t, L1 vs the exact Gaussian; a top-hat at tau_cell = 1e4 (quick and full, ~20 s) | \|growth/(2 D t) - 1\| <= 2e-3 (1e-4 in 2-D) at tau_cell >= 10; L1 within 5 % of the reference; top-hat within [bg, bg + amplitude] to round-off; tau_cell = 1 reported only |
| `marshak` | `rad_marshak` | non-equilibrium Marshak wave into a cold slab, constant c_v (no analytic solution: not Su & Olson) | E, T > 0 and <= the bath (maximum principle); E non-increasing into the slab; front x_f (T = T_b/2) within 5 % of the reference 0.535 |
| `cart_stretch` | `rhse_cart`, `mhd_rhse_ct`, `wave_cart`, `mhd_wave`, `rad_diffusion`, `rad_marshak`, `rad_shadow` | a stretched Cartesian x1 (`mesh/use_grid_stretch_r`; f_stretch_r = 2 for the envelopes, 1 elsewhere): the radiative envelope at rest under the dynamic WB (`wb_dirs = all`), hydro uniform / stretched / stretched, and `<mhd>` without and with an oblique field (div B); radiating sound and fast magnetosonic waves and the diffusion pulse on nested stretched grids (self-convergence); diffusion against the exact Gaussian; Marshak against uniform 512; the shadow with the ray slab; the periodic box: mass, energy, momentum (p_ledger), 2 MeshBlocks along x2 and 2 x 2 along x1, x2 (`layout_tile_x1`), restart 10 + 10 (full only, ~7 min) | v/c_s <= 3e-4 uniform, 1.6e-3 stretched (`<mhd>` with a field 1e-3); div B <= 1e-11; orders >= 1.8 (the sound wave 1.3); diffusion L1 <= 1.6e-3, sum E dx drift <= 1e-12; Marshak L1 <= 0.03; umbra <= 0.02, lit_err <= 0.03; dM <= 1e-14, dE <= 1e-13, P END <= 1e-15, radiation step's P book <= 1e-14; layouts and restart bitwise |
| `advect_uniform` | `rad_advect_uniform` | uniform thick medium at 0.01 c at the coupling's fixed point (quick and full, ~3 s) | max relative change of T <= 1e-5, of E <= 1e-4 |
| `axis_exchange` | `wave_cart` | a radiating wave of amplitude 0.3 with feedback, 12^3, tau_cell ~ 1, along x1, x2, x3 and the diagonal, the axes exchanged afterwards (quick and full) | x2 against x3 <= 1e-12 of the field's maximum; x1 against x2 reported (the lines start on the x1 faces, and the thin share comes from the x1 faces) |
| `advect_face` | `rh_thick`, `shell_sp` | `advect_face = hydro` in an opaque, convectively unstable layer against linear theory; order in time with stiff exchange; first-order faces; restart, retry, MeshBlocks | v of the wave 1.1e3 to 1.4e3 cm/s (exact 1.29e3); order >= 1.9; dE, dLz <= 1e-13; bitwise |
| `advect_pulse` | `rad_advect_pulse` | diffusing radiation pulse advected at 3e7 cm/s (Krumholz et al. 2007) vs the same pulse at rest shifted by v t; both vs an independent 1-D solver (`ref/make_pulse_ref.py`), itself checked on the exact small pulse | L1 <= 3e-3 at every dump; the last within 5 % of 9.1e-4; against the solver <= .002 moving (.0014) and at rest (.0010); in `advect_face_all` with HLLC and HLLE, there also the order from 256 to 512 cells >= 1.8 |
| `shadow` | `rad_shadow` | opaque clump in a thin gas illuminated by a 1740 K bath (Hayes & Norman 2003), 3 light-crossing times, vs the run without the clump | radiation left in the geometric umbra behind the clump <= 2 % (measured 0.61 %); cells whose sight lines miss the clump unchanged to 2 % |

Not ported: `beam`, `pulse1d` (free streaming of a set-up packet in vacuum: the gas is not
initialised by the problem generator and the sc formal solution has no source there, so
the packet does not move); `jump`, `advect_shear` (no such `vet_test` in the problem
generator); `equil`, `equil_table` (= `thermal_eq`), `atmosphere` (= `nlte_*`);
`g5_pulse2d` is part of `diffusion`.

## The same physics on the three grids

These tests run one deck and one scorer (`geotests.py`) on a Cartesian box (`_cart`), a
spherical-polar grid (`_sp`: a 90 deg wedge;
for the shadows, the crossing beams and the pulses the full sphere with its poles) and
the cubed sphere (`_cs`), with the same objects at the same places and about the same cells. The
objects are spheres 3 cells in radius; their exact light is traced by the test through the
staircase of cells that the grid makes of them, so the score holds the scheme's error and not the
shape of the staircase. On the cubed sphere they sit on a panel edge. Bounds come from physics or
from the Cartesian result at the same resolution. **A test that misses its bound stays a FAIL.**

The exact light of `geo_clump`, `geo_shadow`, `geo_pole`, `geo_crossing`, `geo_wall` and
`geo_graze` is minutes of numpy that depend only on the grid and on the start's opacity and
source.  `ref/exact_light.npz` holds it, and the md5 of the source text that computed it.
A test whose start the file does not hold, and every test once that source text is another
one, computes it and says so.  `VET_EXACT_NEW=DIR` makes every test compute it anew, and
`ref/make_exact_light.py DIR` writes the file from that.

| test | deck | what | criterion |
|---|---|---|---|
| `geo_graze_*` | `geo_objects` | the second sphere on a line that goes 4 cells along each lateral axis for one along x1, opaque and half opaque: steady light in its shade, E and the lines' J, against exact cell means | shade within 1 to 2.5 %, L1 0.02 to 0.045, by grid. Met by `_sp`; known limits of `_cart`, `_cs`, `_spw`, `_spt`: too few directions at one sharp edge of a shadow |
| `geo_turn_cs` | `geo_objects` | three spheres turned by four rotations that take the cubed sphere into itself | the same light in the turned cell: J 2e-12, E 2e-10 of the largest, J 4e-7 of its own |
| `geo_pulse_cut` | `geo_pulse` | the diffusing pulse at rest and carried 2 cells, with the ray cut (`ray_cut_err` = 1e-4) against without | L1 1e-4, 1e-4, carried way 2e-4 cells: the error the cut may make; the run without has no shell below the cut |
| `advect_contact` | `rad_advect_pulse` | two contacts between hot light and dense gas at equal total pressure, carried 4.5 cells or at rest, against no change | wanted 1 %; a known limit: false speed .04 (rest), .07 of the sound speed, pressure 15 % |
| `geo_pole_spf` | `geo_objects` | a beam and a shadow across the polar axis of the full sphere | beam 0.8 to 1.4 of the exact light, L1 <= 0.35 |
| `geo_front_sp` | `bath_uniform` | a light front from a sphere switched on in a dark shell, c t = 1 in steps of one cell | energy within 2 %, front within 1 cell, L1 <= 0.15 |
| `geo_doppler_sp` | `bath_uniform` | an absorber of optical depth 2 that turns rigidly at 0.1 c, against the exact light | E 2 %, F_r 3 %, F_phi 5 % |
| `geo_diffusion_*` | `rad_marshak` | the flux of lines and moments in thick gas against the diffusion limit | error within the test's own tolerance |
| `geo_x1_sp`, `geo_layer_*`, `geo_poison_*`, `geo_noise_*` | `geo_objects` | MeshBlocks along x1; 2:1 layers; NaN and huge values in every cell that must not be read; noise; ranks and restart | bitwise (layers: blocks across 1e-8) |
| `flux_trans`, `flux_trans_fine` | `bath_uniform` | one static shell from 100 to 6e-4 optical depths a cell: scattering only, absorption, a mix, against 1-D transport | E 3 %, F r^2 1 %, P/E 0.02, F/(cE) 0.02 |
| `flux_advect` | `bath_uniform` | moving gas with a gradient of the source: lab flux and the force on the gas | E 0.5 %, F 1 %, force 5 % |
| `flux_pulse` | `bath_uniform` | a pulse in gas at 0.05 c that leaks from thick into thin gas while it is carried, c dt = 1, 3, 10 cells, against photon packets | energy 1 %, width 3 %, L1 5 %, place half a cell |
| `moving_drag`, `moving_drag_sp`, `moving_drag_cs` | `rad_diffusion`, `bath_uniform` | a pulse of light in thick gas moving at 0.3 c, along an axis and oblique, against the exact spread 1 - n n beta^2; a shell of light in gas that flows out at 0.2 c and turns, against photon packets (`ref/moving_drag_mc.cpp`) | spread 2 %, mixed term and place .5 %; shells: E and F_phi 2 %, F_r 3 %, width 1 % |
| `flux_heat` | `bath_uniform` | a pulse in absorbing gas that holds 100 times the light's energy, c dt = 3, 28, 285 cells | L1 of E <= 2 % |
| `flux_edge`, `flux_edge_short` | `bath_uniform` | a sharp edge of opacity (1000 or 30 against 0.03 a cell) carried by the gas | T 2 %, E 5 %, momentum 10 %; `_short` also 32 to 256 cells against 256 and against an independent 1-D solver (`ref/flux_edge.txt`): T 2 %, E 5 %, the whole momentum 10 % (the gas pressure's; the light's force is 1.5 % of it and not judged). Known limits of `flux_edge`: 0.9 cells a step (the gas's own rk2 + plm puts the density 7.5 % off, and T and E of the cells beside the edge follow it; stars take 0.3) and E beside the edge at 0.3 (0.221, wanted 0.2). Known limits of `_short`: E beside the edge (0.285, wanted 0.2) on 32 cells, the velocity of the nearly empty cells (0.28, wanted 0.1) |
| `flux_flash` | `bath_uniform` | a flash at one place in an empty shell: when each cell has had half its light | 1.5 cells rms; energy 1 % |
| `flux_breakout` | `bath_uniform` | a radiation-dominated shock at 0.1 c runs from optical depth 1000 into thin gas: the flash at the top against an independent 1-D solver with the same equations (`ref/breakout_ref.cpp`) | energy 1e-3, height and width 5 %, light 2 % at 1 cell a step; its miss at least halved from 128 to 256 shells |
| `cloudy_slab` | `geo_objects` | a cloudy atmosphere where light scatters 99 times of 100 (blobs 30 times denser or thinner), gas at rest, against a Monte Carlo; the cells of a star and half of them | mean E 3 %, its column pattern 2 %, F_r 10 %, push 5 %; at half the cells 1, 1, 3, 2 %; known limits
| `star_spots`, `_b`, `_h`, `_hb` | `geo_objects` | hot spots and cold clumps, wide and one cell small, at the photosphere of a star-like atmosphere, in steady light against exact light; `_h`: contrasts of an evolved star | E, F_r 10 %, sideways flux 25 % by range of depth; known limits in `ref/references.json` |
| `geo_clump_*` | `geo_objects` | steady light of a glowing sphere in near-vacuum, 0.5, 1, 2 and 20 optical depths a cell: E over the exact light in all thin cells within 2 radii, in front (along x1), beside and diagonally, inside (reported); `star`: the same with the gas coupled, which on sp runs the solver branch compiled for the stars (`UseSphArgs`) | E within 5 %, each direction within 10 %, L1 <= 0.1, `star` <= 1e-3 |
| `geo_time_*` | `geo_objects` | an opaque and a half-opaque sphere switched on, c dt / dx = 0.93 ... 0.06 at a fixed grid | order >= 1.9 at every pair |
| `geo_shadow_*` | `geo_objects` | a glowing and a cold opaque sphere in line along x1 and along a lateral axis | light in the shade within 25 % of the exact, L1 <= 0.1 |
| `geo_crossing_*` | `geo_objects` | the light of two spheres crossing at right angles | E within 5 % of the exact sum, L1 <= 0.1. |
| `geo_pulse_*` | `geo_pulse` | a diffusing pulse in thick gas (40 depths a cell) against the diffusion equation, and the same carried by the gas (sp: turning about z; cs: over panel edges, the angle of the pattern against the gas's), each also across 2:1 layers | L1 <= 2 x the Cartesian value, total E within 1 %, cs angle within 5 % |
| `geo_thick_*` | `geo_pulse` | the pulse at rest, structure in all three directions, 20 / 10 / 5 depths a cell | order in space of E, F_r >= 1.9 |
| `geo_time_w_*` | `geo_pulse` | gas pushed by the light, deck D's numbers; the weight of the kinetic share held at 0, 0.3 and 1 and natural between 0 and 1; dt T/128 to T/1024 | order >= 1.9 at every pair (E, F_r, T, v_r) |
| `geo_exact_*` | `bath_uniform` | light with an exact answer (`_sp`: a 60 deg wedge, `_spf`: the full sphere, `_cs`). uniform: walls and gas at E = 1; vacuum: a bright inner sphere and nothing outside, E and F against the dilution; the rays' J too where the build writes it | uniform to 1e-12; E within 5 %, F within 1 % of the dilution |
| `geo_wall_*` | `geo_objects` | two small spheres in near-vacuum, 6 light crossings: the largest E anywhere, and the light in the three rows nearest the open inner wall against the exact | no E above the hottest source; the light within 5 %, L1 <= 0.1. `geo_wall_cart`, a known limit: L1 .145, single dark cells 3.5 x too bright, too few directions |
| `geo_bits_*`, `geo_ranks_*` | `geo_objects` | the same spheres on one rank: MeshBlocks along x1, x2, x3 against one, a restart; cart, sp, cs also in small blocks (band_past_block); 4 ranks against 1 | bitwise; no NaN |
| `cross_stall_sp`, `cross_stall_cs` | `geo_objects` | a glowing opaque sphere in clear gas with the gas coupled, on the full sphere and beside a cubed-sphere seam, 4 steps: solves that stall take the off-diagonal stress flux into their rows; 4 ranks with cut, poisoned blocks and a restart against the plain run | at least one such solve, none stalls again or fails, no E from the floors above rounding; bitwise |
| `geo_ranks_own` | `geo_objects` | the same on a wedge 0.5 rad wide in phi (no simple part of the circle), one MeshBlock across it, its own neighbour, two along theta: 2 ranks against 1 | bitwise |
| `geo_light_*` | `geo_objects` | the output `vet_vsc` (`_cart`, `_sp`, `_cs`): its J and its flux, about the three face families, against J and the half ranges of the closure the solver reads | round-off (1e-12 of the largest J) |
| `geo_shadow_spw` | `geo_objects` | `geo_shadow_sp` on a 90 deg wedge | as `geo_shadow` |
| `geo_steady_*` | `geo_pulse` | thin gas at rest with a lateral pattern of density and temperature, settled at two time steps; some faces carry c E | E the same to 1e-7 of its mean; at least one face at the bound |
| `star_face_light` | `star_small` | the light of a balanced stellar surface on cells of about one optical depth (needs `--star-exe`) | a cell's flux, which drives the gas, is the mean of its two faces' to 1 % at optical depths 10 to 0.1 |
| `star_layer_sp`, `star_layer_cs` | `star_small`, `star3d_cs_small` | a star at rest with the damping layer inside and (sp) in cells attached below the inner wall, from the balanced start; restart, also of a `star_ic_equil` start that ends with its first round, on both meshes and (sp) with `<mhd>` (needs `--star-exe`) | v <= 1e-4 of the sound speed, L constant to 1e-3 (cs: 1e-2, 1e-2); restart identical |

What exists on which grid ("-": no test; "n/a": meaningless there):

| physics | Cartesian | spherical polar | cubed sphere |
|---|---|---|---|
| light of opaque / half-opaque bodies | `geo_clump_cart`, `idort_cylinder` | `geo_clump_sp` | `geo_clump_cs` |
| shadow, crossing beams | `shadow`, `idort_shadow*`, `idort_beams`, `layer_beams`, `geo_*_cart` | `geo_shadow_sp`, `geo_crossing_sp` | `geo_shadow_cs`, `geo_crossing_cs` |
| order in time, smooth | `order_stiff`, `geo_time_w_cart` | `order_time*`, `order_steady*`, `order_thin_shell`, `geo_time_w_sp` | `geo_time_w_cs` |
| order in time, a star | n/a | `order_star_column` | `order_star_column_cs` |
| order in time beside a body | `geo_time_cart` | `geo_time_sp` | `geo_time_cs` |
| order in space, thick | `geo_thick_cart` | `order_thick` (radial structure only), `geo_thick_sp` | `geo_thick_cs` |
| diffusion, advected diffusion | `diffusion`, `advect_pulse`, `geo_pulse_cart` | `geo_pulse_sp` | `geo_pulse_cs` |
| 2:1 layers | `layer_rays`, `layer_restart`, `geo_pulse_cart` | `layer_*`, `geo_pulse_sp` | `layer_*`, `geo_pulse_cs` |
| conservation, restart, layout | `momentum_box`, `x1_blocks_cart` | `*_sp` | `*_cs` |
| envelope at rest (WB) | `cart_stretch` | `wb_sp`, `wb_ext` | `wb_cs` |
| damping layer, attached cells | n/a | `star_layer_sp` | `star_layer_cs` (inside only) |
| gas flowing over the pole | n/a | - (bodies and light at rest: `geo_*_spf`) | n/a |

On spherical polar the lines take their theta walls from `mesh/ix2_bc`, `ox2_bc`, as the moments do.

There is no key or build flag that sends a deck of `UseSphArgs` through the general solver code
instead; the two were compared once with a patched binary.

## Star settings

The decks run the settings of the production star decks (`inputs/stars/`) where a test can
take them: cfl 0.3, `dt_retry` with the stars' factors, three ghost zones, tile mode, the
radiation signal speed with `rad_signal_speed_diff` and `_phase`, FOFC,
`dfloor_flux_limit`, `dfloor_keep_velocity`, `solver_maxit` 200, `update_exchange_local`, the default solver tolerances,
and on spherical-polar decks the 60 deg wedge with Gauss-Legendre 7 x 18 and the
interpolated, symmetrised walls (cubed sphere: 10 x 12). Not taken:

- everything in code units: the floors (`floorcap_*`, `floor_from_ekin` (general EOS only),
  `floor_pay`, `e_floor`, `vceil`), tables and the general EOS: these are covered by the
  tests that name them (`floor_pay`, `floor_dt`, `floorcap_spin`, `ceiling_metric`) and by
  `star_smoke`;
- `layout_tile`: the 60 deg wedge (the 2 x 2 difference is above its bound there)
  and the budget norms (8e-8), and `dfloor_keep_velocity` (it creates energy);
- `radwave`: the budget norms (one phase speed 3.1e-3, bound 3e-3) and, per case,
  `rad_signal_speed_phase`;
- `order_time`: the wedge; `wedge_sym` sets its own walls;
- decks with a fixed `dt` (`deckD`, `rad_diffusion`, `rad_marshak`, `thermal_eq`): `dt_retry`
  (a retry changes the cap of a fixed step);
- the theta-periodic seam key (the decks' theta walls are mirrors), the dynamic
  well-balancing (it needs the star problem generator: `wb_star`) and `steady_init = steady`
  (the decks start from their own analytic states); Cartesian decks have no lines from
  a star's base.

Notes on the results of this release:
- **L_z.** `dLz` is the drift of `Lz_tot` (gas + radiation + the L_z ledger of the radiation
  solve). It is round-off (2e-16) by construction: the ledger books what the step does not
  conserve, so `dLz` checks the bookkeeping, not the conservation. The conservation error
  is the ledger's growth, `dLz_gr` (gas + radiation alone): 8.3e-6 on `shell_sp`, from the thin share
  of the cell flux, whose L_z is booked and not returned to the gas. On the cubed sphere `dLz_gr`
  is not a conservation measure, because the history's `Lrz` is the cell vector while the scheme's
  radiation momentum is its face momenta (`LzTotal`).
- **Layout.** Tile mode gives bit-identical results for every layout of whole-tile
  MeshBlocks with one MeshBlock along x1 and x2 (theta): 1 x 2 (along phi) is identical.
  2 x 2 differs after 8 cycles by a few 1e-11 relative (maxrel_2x2 3.9e-11 on CPU and H200 in double; bound 1e-8; bound 6e-8 with the lines in floats, their round-off): this pair has
  vacuum theta walls for the lines, which is outside the tile guarantee, so the test bounds the
  difference instead of requiring 0.
  The `dfl` pair covers the stage-2 outflow limiter: under the SDIRK2 stages the u0
  ghosts held the stage-2 flux state while the interior held the gas state, so the two
  MeshBlocks of a face limited with different donors (before the fix: 1 x 2 differed by
  1.6e-2 of the largest value, dE 1e-8, dLz 3e-9).
- **Floors.** The floor energy of the initial conversion is paid before the t = 0 output, so
  `floor_pay` measures dE from t = 0 (`dE0`, the first step alone, is printed).
- **Narrow wedges.** A phi-periodic wedge may have any width: a line that leaves through one side
  goes on through the other. A stage solve stops at the budget's time-error tolerance, so the mirror
  symmetry of the state holds only to that tolerance; one arm of `wedge_sym` therefore runs tight
  solves (`TIGHT`).
- **Linear momentum.** The scheme does not conserve linear momentum (gas + radiation) in
  general (`p_ledger` books it by operator class): the face-flux cone cut (`flux_cone`), the well-balancing residual and the
  floor velocity rules (`floorcap`, `dfloor_keep_velocity`, the velocity ceiling) change it
  outside the flux form. Where none of them acts the momentum exchange is exact; at amplitude
  1e-3 in `momentum_box` none acts and dP is round-off (below 1e-16).
  In a non-linear box (amplitude 0.1) the cut changes P by up to ~4e-3 of Σ|p_gas| per
  cycle. `momentum_box` therefore reports dP (printed, and kept with `--record`) and does
  not bound it; on spherical polar and cubed-sphere meshes Cartesian P is not a discrete
  invariant at all (local bases), so the test is Cartesian only.
- **Order.** Deck D's successive orders of E, F_r and T are 2.00 over the five time steps.
  The exchange is not stiff in deck D and `order_space`; `order_stiff` is the stiff case.
- **Attached cells and the damping layer** are covered by `star_layer_sp`, `star_layer_cs` and
  `order_star_column`: a star at rest stays at rest. How much the layer absorbs is not tested.

The reference values and tolerances are in `ref/references.json` (measured on CPU with GCC 13
and `-ffp-contract=off`). Bitwise tests (restart, dt_retry, layout) need
no reference: they compare two runs of the same binary. `momentum_box` has only
`"equal": {"warnings": 0}`: its dP is recorded, not bounded.

`references.json` format, per test: `"max": {name: bound}`, `"min": {name: bound}`,
`"equal": {name: value}`, `"near": {name: [reference, relative tolerance]}`; `"last": true`
applies list-valued bounds (orders) to the last element only.
`"open": {name: bound}` is a `min` bound the scheme must reach and does not yet: the test
prints an `OPEN` line every time instead of failing.
`"known": {name: [wanted, present]}` is a `max` or `min` bound the scheme does not reach, with
its cause in `"_known_name"`: `max` / `min` keep the wanted bound, the test prints `KNOWN`, not
`PASS`, and fails if the value gets more than 5 % worse than the present one. Keys that
begin with `_` are notes.

## The decks

`decks/*.athinput` are complete input files. Each starts with a comment on the problem and
names the test's physics and what differs from the defaults. A test changes only a few keys on top (for example `time/nlim`, `time/dt_fixed`,
`mesh/nx1`); `run_tests.py` writes the deck it actually ran as `in.athinput` in each run
directory. To run a deck by hand:

```bash
mkdir run && cd run && OMPI_MCA_hwloc_base_binding_policy=none OMP_NUM_THREADS=4 \
  ../build_cpu/src/athena -i ../tests/vet_clean/decks/shell_sp.athinput
```

## GPU builds

The same suite runs a GPU binary built WITHOUT `-D PROBLEM` (the built-in problem
generators; a `star_vet` binary cannot run these decks): `--exe build_tests/src/athena
--threads 1 --jobs 1` (on MI300A also `export HSA_XNACK=1`). The bitwise tests compare two
runs of one binary and must pass on a GPU too. The reference tests (`order_*`, `nlte_*`,
`thermal_eq`, `wb_*`) must agree with the CPU references within their tolerances; a much
larger difference points at the build (see the CUDA 12.2 warning in
`docs/vet_clean/BUILD.md`). On MI300A (ROCm 7.2) `layout_tile` finds 1 x 2 MeshBlocks (a phi split) 1.9e-11 from one
MeshBlock, where the CPU is bitwise: on a GPU the 1 x 2 case is bounded, not bitwise.

## All tests at once on one machine

`run_tests.py --exe EXEpg --star-exe EXE --pool 28:0,1,2,3:4 --threads 1 --keys time/ndiag=1000`
runs every run of every test side by side: here on 28 cores and cards 0 to 3 with at most 4
programs each (`pool.py`; it needs an MPS server, and leaves room for other people's
programs). `--pool-log FILE` writes when each run began and ended; `--pool-times FILE,..`,
such logs of an earlier time, lets the longest start first. `--queue FILE`: a list of names
that several machines take their tests from. `kill $(cat WORKDIR/pool.pid)` ends it with all its
runs. A new test hands over its runs first and reads them after: `c.run` returns at once, and
using the folder it returns waits for the run; a restart file is removed after `c.join()`.

## Notebooks

`notebooks/` has one Jupyter notebook per test (conservation, thermal equilibrium, order,
well-balancing, non-LTE, momentum box, restart, radiation-acoustic waves, narrow wedges,
floors; `radiation.ipynb` for all the classic radiation tests): each runs its test through
this suite (or loads an existing run) and plots the result against the exact solution or the criterion. Only numpy,
matplotlib and jupyter are needed; see `notebooks/README.md`.

```bash
cd tests/vet_clean/notebooks && ATHENA_EXE=$PWD/../../../build_vettest/src/athena \
  jupyter nbconvert --to notebook --execute --inplace thermal_eq.ipynb
```

## Files

- `run_tests.sh`: builds a CPU binary if needed, then runs `run_tests.py`.
- `run_tests.py`: the tests and the PASS / FAIL logic.
- `vett.py`: readers for AthenaK `.bin` dumps and `.hst` files, the deck writer and the run
  helper (Python standard library + numpy).
- `decks/`: the input decks. `ref/`: reference values and exact solutions.
