# 3-D star tests: spherical polar and cubed sphere

Two small, complete 3-D star decks that use the production scheme (the defaults). Each one runs
in 8 (sp) and 12 (cs) minutes on 4 MI300A APUs, and it starts on one CPU node, where a few cycles show
that the setup works. Use them to check a new build or machine before you start a production
run, and as starting points for your own star decks.

| deck | mesh | star | cells | MeshBlocks | run |
|---|---|---|---|---|---|
| `inputs/stars/star3d_sp.athinput` | spherical-polar wedge: r 20-80 Rsun, theta pi/3..2pi/3, phi 0..pi/3 (periodic lateral walls) | blue supergiant envelope (the BSG production deck at 1/4 of its lateral resolution) | 256 x 64 x 64 = 1.0 M | 16 of 256 x 16 x 16 | 2786 cycles, 9.8 d |
| `inputs/stars/star3d_cs.athinput` | cubed sphere, full sphere: r 25-2530 Rsun (stretched; photosphere at 834 Rsun), 6 faces x 32 x 32 | red supergiant (20.5 Msun, MESA profile from a 22 Msun model; the RSG production deck at 1/4 of its lateral resolution) | 548 x 32 x 32 x 6 = 3.4 M | 24 of 548 x 16 x 16 | 1200 cycles, 13.9 d |

Both decks start fresh from a 1-D profile. On the first cycle the code relaxes the
radiation to its steady state in the initial gas (`steady_init = steady`). The cs deck sets
`steady_tol = 2.0e-7`, see section 3. Both decks use tile layout mode with
16 x 16 lateral tiles (`layout_tile = 16`): any number of ranks that divides the MeshBlock
count gives the same answer, bit for bit. On the spherical-polar wedge the MeshBlocks
may also split x1 (`<meshblock>/nx1` < `<mesh>/nx1`): name `<mesh>/layout_tile_x1` L,
dividing `<meshblock>/nx1` in every layout, and 1, 2 or 4 MeshBlocks along x1 give the
same answer, bit for bit. The cubed sphere's rays take several MeshBlocks along x1 too, but
no star deck or test splits x1 there.

## 1. What you need

1. An AthenaK binary built with `-D PROBLEM=star_vet`: `build_star/src/athena` of
   [QUICKSTART.md](QUICKSTART.md) section 3, a CPU build for the start-up check and a CUDA
   (or HIP) build for the GPU run.
2. The input data in `inputs/stars/star3d_data/`. The decks read them by the relative
   path `star3d_data/...`, so link that directory into the directory you start the run from.

| file | size | used by | what |
|---|---|---|---|
| `bsg_ic.txt` | 0.9 MB | sp | 1-D initial state (r, rho, e, F_r, E; star_ic_cols = 5): the Ma et al. (2026) BSG profile, radiative-only outward integration to the photosphere, isothermal atmosphere, F_r = 0 above the photosphere |
| `bsg_profile.txt` | 0.3 MB | sp | the MESA profile (r, T, rho, M, kappa, F_r) that `star_ic_profile` interpolates (the BSG reference initial state); a thinned copy of the full profile, which is not in the repository: `star_bsg.athinput` needs the full one (`TABLES/bsg/bsg_profile.txt`), this copy can stand in for a test run |
| `bsg_rosseland.txt` | 0.8 MB | sp | Rosseland-mean opacity incl. electron scattering, OPAL via MESA `kap` (GS98, X 0.70, Z 0.008), on log T x log rho |
| `bsg_planck.txt` | 0.8 MB | sp | Planck-mean absorption opacity, TOPS above log T 4.2 and Ferguson et al. (2005) below (blend 4.0-4.2), same grid and composition |
| `rsg_ic.txt` | 2.6 MB | cs | 1-D initial state of the 20.5 Msun RSG (MESA model, 22 Msun initial, alpha_MLT 3), built for the code's EOS and opacities; floor 1e-20 (isothermal tail above the MESA column) |
| `rsg_rosseland.txt` | 0.8 MB | cs | Rosseland mean (OPAL / Ferguson via MESA `kap`, X 0.654, Z 0.0198) |
| `rsg_planck.txt` | 0.8 MB | cs | Planck mean (TOPS / Ferguson, same composition) |

The two BSG profiles are thinned copies of the production files (28 MB and 49 MB). Rows
are kept every 3e9 cm and wherever a column changes by more than 0.002 dex. Linear
interpolation of the copies reproduces the full files to better than 3e-4. Each file's
header records its source. The cs deck builds its gas EOS table (H/He ionisation) at start-up
from the `<hydro>` `eos_*` keys, so it needs no EOS file. md5 sums:

```
14d68b29b855cc83dc1c441661bbb766  bsg_ic.txt
8c9460946b4580ba4a5a8b7173b26220  bsg_profile.txt
c116f402987a6ce03e2d8f872e0ff94c  bsg_rosseland.txt
318193f5b032cb7988c41d9e76462d31  bsg_planck.txt
1646b308535ce66d81e6c6f85a0dcbd8  rsg_ic.txt
398243da9cd2e12de84b53bb3d2097a0  rsg_rosseland.txt
2c221acf7162bf54052a033b882f07d5  rsg_planck.txt
```

## 2. Run

Set up a run directory once, outside the checkout (`ATHENAK` names the `athenak/` directory):

```bash
export ATHENAK=/path/to/athenak
mkdir -p star3d && cd star3d
ln -s $ATHENAK/inputs/stars/star3d_data .
cp $ATHENAK/inputs/stars/star3d_sp.athinput $ATHENAK/inputs/stars/star3d_cs.athinput .
```

### One CPU node: does it start? (a few cycles)

Use one MPI rank per MeshBlock (16 for sp, 24 for cs) and one OpenMP thread per rank:

```bash
export OMP_NUM_THREADS=1
mpirun -np 16 $ATHENAK/build_star/src/athena -i star3d_sp.athinput -d run_sp_cpu time/nlim=3 > run_sp_cpu.log 2>&1
mpirun -np 24 $ATHENAK/build_star/src/athena -i star3d_cs.athinput -d run_cs_cpu time/nlim=2 > run_cs_cpu.log 2>&1
```

Measured on one 2 x 56-core Intel Xeon Platinum 8480+ node (gcc 13, Open MPI 4.1, ranks pinned to cores): sp
3 cycles in 128 s; cs 2 cycles in 125 s (685 s when the node is shared with other jobs;
both at once on a shared login node: sp 220 s, cs 372 s). Each run writes its t = 0 dumps (sp 0.2 GB, cs 0.6 GB); delete `run_*_cpu` after.
Most of that is the start-up (the profile, the ray tables and the steady radiation start).
A cycle then costs about 25 s (sp and cs). Fewer ranks also work (any divisor of the MeshBlock
count), only slower.

### 4 GPUs: the test run

Use one MPI rank per GPU. With Slurm:

```bash
srun -N 1 -n 4 --gpus-per-node=4 env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 \
  $ATHENAK/build_star/src/athena -i star3d_sp.athinput -d run_sp > run_sp.log 2>&1
srun -N 1 -n 4 --gpus-per-node=4 env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 \
  $ATHENAK/build_star/src/athena -i star3d_cs.athinput -d run_cs > run_cs.log 2>&1
```

With `mpirun`, use `mpirun -np 4 -x KOKKOS_MAP_DEVICE_ID_BY=mpi_rank -x OMP_NUM_THREADS=1 ...`.
For a run over several nodes of A100s with InfiniBand, also set
`UCX_IB_GPU_DIRECT_RDMA=0`. One node does not need it. Over several H200 nodes, set
`UCX_TLS=^xpmem UCX_IB_GPU_DIRECT_RDMA=no UCX_RNDV_SCHEME=put_ppln`: without them the first message
between nodes fails with `ib_mlx5 ... Local protection error`. With `put_ppln`, two nodes were bitwise
from run to run.

Measured on 4 MI300A APUs (two nodes, `gcc/16 rocm/7.2 openmpi_gpu/5.0`; an earlier version of the
code and, for cs, of the deck):

| deck | wall time | per cycle | simulated time | output |
|---|---|---|---|---|
| sp | 8.0 min (479 s) | 0.17 s | 2786 cycles, 9.8 d (dt 320 s until 8 d, then down to 174 s) | 4 dumps of hydro_w + vet, 0.4 GB |
| cs | 11.9 min (713 s) | 0.59 s | 1200 cycles, 13.9 d (dt 1000 s) | 6 dumps of hydro_w + vet, 1.9 GB |

To make a run shorter, change `time/nlim` (or give `time/nlim=N` on the command line); the sp deck
ends at `time/tlim` (9.8 d), which a longer run must raise too. Dumps are written every 1000 cycles (sp) or 300 cycles (cs), set by `output2/dcycle`
and `output3/dcycle`, and the history every cycle.

## 3. What to look at

Outputs (in the `-d` directory; prefix `bsg3d` for sp, `rsg` for cs):

- `PFX.user.hst`: the energy budget and luminosities, one row per cycle. The column names are
  in the header line `#  [1]=time  [2]=dt  [3]=L_bot ...`; read columns by name, because
  the two decks have different columns (the RSG adds `w_mlt` and `L_MLT`).
- `bin/PFX.hydro_w.NNNNN.bin` (rho, v, e) and `bin/PFX.vet.NNNNN.bin` (E, F, and the
  flux factors): the dumps.
- The run log (stdout): every `CLEAN WARNING` line and the end-of-run solver summary
  ([OUTPUTS.md](OUTPUTS.md)).

Checks:

1. The return code is 0, and the log ends with the end-of-run summary.
2. `grep -c 'CLEAN WARNING' run_sp.log` gives 0 (the same for cs).
3. The steady start converged (log line `clean_init steady: converged after N passes`).
   The line `clean_init steady pass 1: ... = ...` is a fingerprint of the binary, and a
   new machine or compiler should reproduce it to a few digits: sp `8.220e-11`, cs
   `1.140e-07` (the same on CPU and MI300A). On the RSG the steady-start residual stalls
   near 1.1e-7 of max E. The default tolerance 1e-8 is then never reached, and the start
   ends after 40 passes with a `CLEAN WARNING`, so the cs deck accepts 2e-7. Do not use a
   large pseudo time step (1e6 x dt, the default, as in the BSG deck) on the RSG. It
   does converge, but it moves the RSG surface layers so far from equilibrium that `L_top`
   falls to 0.28 `L_in` within a day and stays there (measured; with the default it stays
   near 1).
   With `problem/star_ic_equil` (the RSG decks with `mlt_flux_frozen`) the same plateau is what
   made the equilibration diverge; the equilibration now holds the convective gas T and makes the
   frozen MLT scaffold the complement of the code's radiative flux (KEYS.md, `star_ic_equil`),
   and a named `rad_vet/steady_n` below its default is FATAL there (the timing decks' `steady_n = 2`
   hid the divergence as a slow drift of `L_top`).
4. Luminosity. `L_in` is the luminosity fed in at the inner boundary, `L_top` the
   luminosity leaving through the outer boundary, `L_bot` the radiative luminosity through
   the innermost faces (erg/s; on the sp wedge these are integrated over the wedge only).
   `L_in` and `L_top` are means over the step that ends at the row's time: compare them
   between runs of different `dt` at `time - dt/2`, or compare the sum of `L_top dt`.
   Expected at the end of the 4-GPU runs:

| deck | L_in | L_top at the end | L_top / L_in at the end | L_top / L_in over the second half |
|---|---|---|---|---|
| sp (over 4.9-9.8 d) | 4.651e37 (wedge) | 4.81e37 | 1.035 | 0.958 - 1.066 |
| cs (at 13.9 d; falling, see below) | 6.837e38 | 6.74e38 | 0.986 | 0.986 - 0.997 |

What the curves look like (the notebook plots them):

- sp: at t = 0, `L_top` is 1600 `L_in`, because the radiation of the initial isothermal
  atmosphere (E = a T^4, F = 0 above the photosphere) streams out. It falls to about
  1.3 `L_in` within 10 cycles; its mean over 0.5-1 d is 1.060 `L_in`, and over 2-3 d it
  ranges from 0.855 to 1.148 `L_in`. The numbers of the table refer to 4.9-9.8 d; after
  about 8 d the model's iron-bump layer (N^2 < 0 over 39-45 Rsun, growth time 0.5-0.6 d) starts
  convecting, seeded by the 5 % noise of the start (inferred); there is no mixing-length scaffold
  in this deck. In a 40 d run of the same deck the kinetic energy is steady from about 15 d
  (1e42 erg on the wedge), the convective flux reaches 0.28 `L_in`, and `L_top` peaks at 1.31 `L_in`
  (13.8 d) and falls by a damped oscillation with a period of 4.0-4.2 d (cause not identified) to a
  5 d mean of 1.04 `L_in` over 35-40 d: it is not settled. On 32^2, 64^2 and 128^2 lateral
  cells (15-20 d, the only interval all three cover) the maximum convective flux is 0.31, 0.27, 0.27
  `L_in`, the mean `L_top / L_in` 1.108, 1.089, 1.089, the maximum rms radial velocity 19, 19, 20 km/s
  and the peak of the power spectrum l = 24; the kinetic energy (7.9, 8.6, 9.6e41 erg) and its growth
  rate (1.5, 1.8, 2.1 per d) still rise with resolution. The deck ends at 9.8 d
  to stay short. `L_bot` stays between 0.87 and 1.25 `L_in`
  over the first 100 cycles while the inner wall adjusts, and within 0.9 % of `L_in` after the first day (1.004 - 1.008 over 4.9-9.8 d).
- cs: `L_top / L_in` starts at 0.987, peaks at 1.10 after about 0.1 d and then falls, to
  0.997 at the start and 0.986 at the end of the second week: **it is not a steady state**. The deck
  carries the convective flux of the red supergiant by a mixing-length scaffold (`mlt_flux_frozen`,
  `mlt_closure = adaptive`) that a ramp (`mlt_ramp_*`, automatic here) takes from 1 to 0 over 105 d
  (`w_mlt` 0.96 at 13.9 d, 0.54 at 50 d, 0.01 at 100 d). At 32 cells per cube-face edge the resolved
  convection does not take over: in a 100 d run `L_top / L_in` is 0.71 at 50 d and 0.19 at 100 d, while
  `L_bot` stays at 1.00, the rms velocities in the unstable layer stay below 0.2 km/s (mixing length: 2-3 km/s) and the
  surface cools. The decline follows `w_mlt` (correlation 0.995 over 25-100 d); other causes are not
  separated. This deck tests the machinery on a cubed sphere, it does not show a convecting star: the
  lateral cell at 32 per edge is 1.3-5.6 H_P wide at 800-830 Rsun (0.2 to 7 cells per H_P over the envelope).
  `L_bot / L_in` stays within 0.4 % of 1, and within
  1.4e-3 of 1 after the first day (4e-4 over 4.9-13.9 d).

The photosphere velocities of the sp deck are affected by the gap of the profile between
r = 3.36e12 and 3.65e12 cm (cells 133-159 of the radial grid).

A run that departs from these values by much more than the oscillation amplitude, or
that prints `CLEAN WARNING` lines, is worth a closer look ([OUTPUTS.md](OUTPUTS.md)).

## 4. Notebook

`docs/vet_clean/notebooks/star3d.ipynb` (numpy and matplotlib only) reads the two runs and
plots:

- `L_top`, `L_bot`, `L_in` and `L_top / L_in` against time, from `user.hst` by column name;
- the density contrast `rho / <rho>_shell - 1` and `log10 E` of the last dump in a
  meridional and an equatorial plane (sp: the middle phi column and theta row; cs: the planes
  y = 0 and z = 0 through the cube faces);
- shell-averaged rho and E of the first and the last dump.

Set the two run directories in the first cell (`RUNS`), or set the environment variables
`STAR3D_SP` and `STAR3D_CS`, then run all cells:

```bash
STAR3D_SP=run_sp STAR3D_CS=run_cs jupyter nbconvert --to notebook --execute \
  $ATHENAK/docs/vet_clean/notebooks/star3d.ipynb --output star3d_run.ipynb --output-dir .
```

The notebook in the repository was executed on the 4-MI300A runs above.

## 5. From the test to a production run

The production decks (`inputs/stars/prod/`, [RUN.md](RUN.md) section 2) differ from these decks in
resolution, MeshBlock size (`layout_tile` must equal the lateral MeshBlock size), run length and
outputs, and in the inner boundary: attached cells or layers, a damping layer, and a start balanced
on the grid ([SCHEME.md](SCHEME.md), sections 3 and 4). The lines of light: section 6.
The decks of m35mms, bsg, m35zams and t9l62 name `newton_conv_max = 1e-8`: a step's passes end when none changes
a cell's energy by more than this part of its budget (the code's default is 1e-9); a step takes 5 % longer than with 1e-7
for m35mms, 0 to 9 % for the others.

## 6. The lines of light: settings for each kind of star

The light travels along long lines that all cells share (`ray_trk_*`, [KEYS.md](KEYS.md)). The code's
defaults are safe for any star; the decks name what is chosen for theirs.

| star | decks | `ray_trk_ang` | lines from each base cell | `ray_trk_past` |
|---|---|---|---|---|
| hot stars (m35mms, m35zams, bsg) | `prod/m35mms`, `prod/m35zams`, `prod/bsg`, `star_m35mms`, `star_bsg` | 0.3 (default) | 12 x 8 = 96 (default) | not named (0) |
| t9l62 | `prod/t9l62`, `star_t9l62` | 0.3 (default) | 96 (default) | not named (0) |
| red supergiant | `star3d_cs`, `docs/vet_clean/migrate/rsg_prod` | 0.3 | 24 x 8 = 192 (`ray_trk_nc = 24`, `ray_trk_npsi = 8`) | not named (0) |

- `ray_trk_ang` is the angle between the lines a cell sees near its horizon: 0.3 is the
  default, and every price below is for it.
- `ray_trk_past` is not named in the decks of the four stars: with 0, the code's default, the light of each past
  state is walked on its own. 1 is the faster choice, for a star whose time step falls: the lines are walked once
  for the light of the old steps, and the change since the step before is kept as one part a stretch. Seconds a
  step on four H200, evolved stars:

  | star | 0 | 1 |
  |---|---|---|
  | m35mms | 1.095 | 1.015 (-7 %) |
  | t9l62, dt 87 s | 1.946 | 1.852 (-5 %) |

  The error in E near the top of the star, as a part of the error that the time step itself makes there:

  | star | 0 | 1 | the step's own, of E |
  |---|---|---|---|
  | m35mms | .020 | .11 | 2.4e-4 |
  | bsg | .080 | .31 | 3.5e-5 |
  | m35zams | .45 | 2.9 (7e-7 of E) | 2.4e-7 |
  | t9l62, three ranges of shells | .19, .070, .004 | .68, .31, .056 | |

  A run may go from 0 to 1 at a restart, not back.
- The red supergiant takes twice the lines from its base. A step then costs 5 % more (1.67 against
  1.60 s, 64 x 64 cells a panel, two H200).
- `ray_trk_old = 0` (steady light, not named in the decks: 3, stored light) lets light cross the grid at
  once in the closure; the moment equations keep dE/dt and dF/dt. Not for light fronts such as a shock
  breakout. A step takes 17 % (m35mms), 25 % (bsg), 15 % (m35zams) and 19 % (red supergiant) less time
  than with stored light (measured with `ray_trk_past = 3` on the hot stars), and 1.5 to 6 GB less GPU memory. Over 10 to
  12 quiet steps the luminosity at the top is the same to 1e-6; longer runs have not been compared.
  `ray_trk_past` then has no effect.

GPU memory with stored light on four H200 (143 771 MiB each): the peak of the fullest card.

| star | cells | step dt [s] | from the start, 5 steps [MiB] | evolved, 18 steps [MiB] |
|---|---|---|---|---|
| t9l62 | 535 x 256 x 512 | 87.2 | 139 707 | 139 299 |
| t9l62 | 535 x 256 x 512 | 43.6 | | does not fit: the run stops |
| m35mms | 380 x 256 x 256 | 12.0 | 34 919 | 33 551 |
| m35mms | 380 x 256 x 256 | 6.0 | | 33 797 |
| bsg | 320 x 256 x 256 | 169 | 24 353 | 33 609 |
| m35zams | 424 x 128 x 128 | 3.48 | 14 441 | 13 309 |
| red supergiant (`star3d_cs`, 192 lines) | 6 x 548 x 32 x 32 | 1012 | 14 455 | |
| the same | 6 x 548 x 64 x 64 | 1012 | 32 939 | |
| the same | 6 x 548 x 128 x 128 | 1012 | 104 085 | |

**t9l62 with stored light therefore has no room for a smaller time step on four such cards.** When dt falls the run
stops with an out-of-memory message (`trk_lag`); [TRACKS.md](TRACKS.md), Known limits.

`star_t9l62` names `ray_trk_ang = 0.3` alone.
`star3d_cs_small` (the tests' star) and `star3d_sp` name none of these.
