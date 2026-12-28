# 3-D star tests: spherical polar and cubed sphere

Two small, complete 3-D star decks that use the production scheme (the defaults). Each one runs
in 20 minutes on one H200 (sp) and 12 minutes on 4 MI300A APUs (cs), and it starts on one CPU node, where a few cycles show
that the setup works. Use them to check a new build or machine before you start a production
run, and as starting points for your own star decks.

| deck | mesh | star | cells | MeshBlocks | run |
|---|---|---|---|---|---|
| `inputs/stars/star3d_sp.athinput` | spherical-polar wedge: r 20-80 Rsun, theta pi/3..2pi/3, phi 0..pi/3 (periodic lateral walls) | blue supergiant envelope: the star of `prod/bsg`, its radial grid (16 damping cells attached below x1min) and balanced start, at 1/4 of its lateral resolution | 272 x 64 x 64, in layers | 161 of 16 x 16 x 16 | 7946 cycles, 20 d |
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
| `bsg209_ic.txt` | 1.3 MB | sp, `prod/bsg` | the blue supergiant: 1-D initial state (r, rho, e, F_r, E, T, F_MLT/F; star_ic_cols = 5) rebuilt from a MESA profile (profile 209) with this directory's Rosseland table: its T(P) integrated again in hydrostatic balance; below 1.25e12 cm the column goes on inwards for the cells attached below `x1min` |
| `bsg_ic.txt` | 0.6 MB | tests | 1-D initial state (r, rho, e, F_r, E; star_ic_cols = 5) of our own blue supergiant (below): hydrostatic, light carries all of L in every row, 4 pi r^2 F_r = L above the photosphere too; the atmosphere thins out to rho 1e-20 |
| `bsg_profile.txt` | 0.4 MB | tests | the same star (r, T, rho, M, kappa, F_r) up to rho 1e-14 (3.81e12 cm; the photosphere is at 3.69e12 cm), which `star_ic_profile` interpolates; above its last row the code puts an isothermal atmosphere with F_r = 0. `star_bsg.athinput` is set up for another file, the profile of the star of Ma et al. (2026), which is not in the repository (`TABLES/bsg/bsg_profile.txt`); this one can stand in for a test run (`star_gm` and `implicit_flux_x1min`: the header of `star_bsg.athinput`) |
| `bsg_rosseland.txt` | 0.8 MB | sp, `prod/bsg`, tests | Rosseland-mean opacity incl. electron scattering, OPAL via MESA `kap` (GS98, X 0.70, Z 0.008), on log T x log rho |
| `bsg_planck.txt` | 0.8 MB | sp, `prod/bsg`, tests | Planck-mean absorption opacity, TOPS above log T 4.2 and Ferguson et al. (2005) below (blend 4.0-4.2), same grid and composition |
| `rsg_ic.txt` | 2.6 MB | cs | 1-D initial state of the 20.5 Msun RSG (MESA model, 22 Msun initial, alpha_MLT 3), built for the code's EOS and opacities; floor 1e-20 (isothermal tail above the MESA column) |
| `rsg_rosseland.txt` | 0.8 MB | cs | Rosseland mean (OPAL / Ferguson via MESA `kap`, X 0.654, Z 0.0198) |
| `rsg_planck.txt` | 0.8 MB | cs | Planck mean (TOPS / Ferguson, same composition) |

`bsg209_ic.txt` is a star of 19.7 Msun and 1.45e5 Lsun, photosphere at 52.2 Rsun (3.63e12 cm), Teff 15.6 kK,
X 0.70, Z 0.008. Light carries all of L at the start. By N^2 its iron opacity peak (2.72e12 to 3.13e12 cm) and a helium
layer under the surface (3.47e12 to 3.56e12 cm) are unstable; with the diffusion of light the iron layer grows by e in
0.78 d and the helium layer in 178 d.

`bsg_ic.txt` and `bsg_profile.txt` are another star, the small one of the tests, made with [tools/ic_star](../../tools/ic_star/README.md)
(`specs/bsg_own.yaml`, then `star3d_files.py`): 20 Msun, 1.46e5 Lsun, photosphere at 53.0 Rsun,
Teff 15.5 kK, X 0.70, Z 0.008, integrated from the surface inwards with the opacity table
below; no stellar evolution model went into it. Light carries all of L, also in the
two layers that are unstable to convection, the iron opacity peak (2.75e12 to 3.18e12 cm) and the
helium one under the surface (3.52e12 to 3.62e12 cm), so that a start at rest has no jump of
the flux. Rows are kept every 3e9 cm and wherever a column changes by
more than 0.002 dex. Each file's header records its source. The cs deck builds its gas EOS table (H/He ionisation) at start-up
from the `<hydro>` `eos_*` keys, so it needs no EOS file. md5 sums:

```
4f6dd913e51671742c9ea252e2418159  bsg209_ic.txt
547ec8b98955b8fbc1c56733e093b8dc  bsg_ic.txt
91ac52e4bbd62f7fa8f5564865bd6c32  bsg_profile.txt
b135339f518b1f354ee1b4b81c582cab  bsg_rosseland.txt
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

Use at most one MPI rank per MeshBlock (sp has 161, cs 24) and one OpenMP thread per rank:

```bash
export OMP_NUM_THREADS=1
mpirun -np 16 $ATHENAK/build_star/src/athena -i star3d_sp.athinput -d run_sp_cpu time/nlim=3 > run_sp_cpu.log 2>&1
mpirun -np 24 $ATHENAK/build_star/src/athena -i star3d_cs.athinput -d run_cs_cpu time/nlim=2 > run_cs_cpu.log 2>&1
```

Measured on one 2 x 56-core Intel Xeon Platinum 8480+ node (gcc 13, Open MPI 4.1): sp 3 cycles in 1145 s with 16 ranks
(41 000 cells each) on a node shared with other jobs. Almost all of it is the balanced start, some 30 passes of the light
over the grid at about 30 s each; with `problem/star_ic_equil=false problem/star_ic_equil_last_march=false` it takes 123 s, but the
star then does not start at rest. cs 2 cycles in 125 s (685 s on a shared node). Each run writes its t = 0 dumps (sp 0.2 GB, cs 0.6 GB); delete `run_*_cpu` after.
A cycle then costs about 12 s (sp) and 25 s (cs). Fewer ranks also work (any divisor of the MeshBlock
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

Measured, sp on one H200 (at times shared), cs on 4 MI300A APUs (two nodes,
`gcc/16 rocm/7.2 openmpi_gpu/5.0`; an earlier version of the code and of the deck):

| deck | wall time | per cycle | simulated time | output |
|---|---|---|---|---|
| sp | 20 min (1204 s) | 0.15 s | 7946 cycles, 20 d (dt 330 s until convection sets in at 6 d, then 163 - 205 s) | 21 dumps of hydro_w + vet, 1.3 GB |
| cs | 11.9 min (713 s) | 0.59 s | 1200 cycles, 13.9 d (dt 1000 s) | 6 dumps of hydro_w + vet, 1.9 GB |

To make a run shorter, change `time/nlim` (or give `time/nlim=N` on the command line); the sp deck
ends at `time/tlim` (20 d), which a longer run must raise too. Dumps are written every day (sp, `output2/dt` and `output3/dt`) or
every 300 cycles (cs, `output2/dcycle` and `output3/dcycle`), and the history every cycle.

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
   new machine or compiler should reproduce it to a few digits: sp `5.015e-08`
   (converged after 13 passes), cs `1.140e-07` (the same on CPU and MI300A). On the RSG the steady-start residual stalls
   near 1.1e-7 of max E. The default tolerance 1e-8 is then never reached, and the start
   ends after 40 passes with a `CLEAN WARNING`, so the cs deck accepts 2e-7. Do not use a
   large pseudo time step (1e6 x dt, the default, as in the BSG deck) on the RSG. It
   does converge, but it moves the RSG surface layers so far from equilibrium that `L_top`
   falls to 0.28 `L_in` within a day and stays there (measured; with the default it stays
   near 1).
   `problem/star_ic_equil` also balances a star with a frozen convective flux
   (`mlt_flux_frozen`). A zone whose convection carries more than the light keeps the column's
   temperature gradient, and its temperature level is found with the rest: the layers above must
   let `L_in` through (on the RSG 1 % above the column's; at the column's own level it was 6 to
   9 % too bright). Weak zones are in radiative equilibrium under the column's F_MLT. The RSG
   and a convective t9 reach 1e-9 g and `L_in` in 17 and 31 rounds (`star_ic_equil_maxit = 60`,
   `star_ic_equil_last_march = true`; KEYS.md). The tracked RSG decks do not use it. A named
   `rad_vet/steady_n` below its default is FATAL with it (the timing decks' `steady_n = 2`
   hid the divergence as a slow drift of `L_top`).
4. Luminosity. `L_in` is the luminosity fed in at the inner boundary, `L_top` the
   luminosity leaving through the outer boundary, `L_bot` the radiative luminosity through
   the innermost faces (erg/s; on the sp wedge these are integrated over the wedge only).
   `L_in` and `L_top` are means over the step that ends at the row's time: compare them
   between runs of different `dt` at `time - dt/2`, or compare the sum of `L_top dt`.
   Expected at the end of these runs:

| deck | L_in | L_top at the end | L_top / L_in at the end | L_top / L_in over the second half |
|---|---|---|---|---|
| sp (at 20 d) | 4.621e37 (wedge) | 4.99e37 | 1.079 | 1.03 - 1.32 |
| cs (at 13.9 d; falling, see below) | 6.837e38 | 6.74e38 | 0.986 | 0.986 - 0.997 |

What the curves look like (the notebook plots them):

- sp: the star starts at rest, balanced on its grid, with a seed of 1e-3 of the gas energy in each of its
  two unstable layers (log lines `unstable r`: the iron layer, l 32, growth 1.48e-5 /s, seeded l 12 .. 54; the helium layer,
  growth 5.8e-8 /s at the most that this grid holds, seeded l 41 .. 54). `L_top` stays within 0.1 % of `L_in` for 5 d while the velocity there grows by e in 0.8 d (0.017 km/s
  at 1 d, 2.2 km/s at 5 d). At 8 d convection carries at most 0.65 `L_in` in the iron layer, at 27 km/s (rms of v_r on a
  shell). The burst reaches the surface later: `L_top` peaks at 1.32 `L_in` at 11.2 d and is 1.03 to 1.16 `L_in` over 13-20 d:
  the star gives out heat that it held before it convected, it is not yet in a steady state. Over 13-20 d the
  iron layer convects at 19-20 km/s and carries 0.26 to 0.31 `L_in` at its strongest shell. `L_bot` stays within 3e-4 of `L_in`.
  The thin gas just above the photosphere begins to oscillate before the convection arrives (5 to 7 km/s at 4-5 d, on
  densities below 1e-12 g/cm3).
- cs: `L_top / L_in` starts at 0.987, peaks at 1.10 after about 0.1 d and then falls, to
  0.997 at the start and 0.986 at the end of the second week: **it is not a steady state**. The deck
  carries the convective flux of the red supergiant by a mixing-length scaffold (`mlt_flux_frozen`,
  `mlt_closure = adaptive`) that a ramp (`mlt_ramp_*`, automatic here) takes from 1 to 0. These
  numbers are of `mlt_ramp_shape = cosine` over 105 d (`w_mlt` 0.96 at 13.9 d, 0.54 at 50 d, 0.01 at
  100 d), which the deck names: the default `growth` leaves the opacity's rise with T out of its linear
  equations, and here the photosphere grows several times faster than they say. At 32 cells per cube-face edge the resolved
  convection does not take over: in a 100 d run `L_top / L_in` is 0.71 at 50 d and 0.19 at 100 d, while
  `L_bot` stays at 1.00, the rms velocities in the unstable layer stay below 0.2 km/s (mixing length: 2-3 km/s) and the
  surface cools. The decline follows `w_mlt` (correlation 0.995 over 25-100 d); other causes are not
  separated. This deck tests the machinery on a cubed sphere, it does not show a convecting star: the
  lateral cell at 32 per edge is 1.3-5.6 H_P wide at 800-830 Rsun (0.2 to 7 cells per H_P over the envelope).
  `L_bot / L_in` stays within 0.4 % of 1, and within
  1.4e-3 of 1 after the first day (4e-4 over 4.9-13.9 d).

A run that departs from these values by much more than the oscillation amplitude, or
that prints `CLEAN WARNING` lines, is worth a closer look ([OUTPUTS.md](OUTPUTS.md)).

### A band of sideways velocity below the convection zone (HLLC)

In a convectively stable layer below the convection zone a band of lateral velocity can grow that is not
physical. It was seen in the 35 Msun main-sequence star at 0.72 to 0.76 of the photosphere's first
radius, with an earlier version of the code. How to know it:

- its wavelength is 9 to 10 cells, at half as well as at the full lateral resolution of the
  production run, and it follows the grid lines;
- on twice as many lateral cells it does not form: 1.7e-6 km/s after 2.6e5 s, against 3.2e-3 km/s at the
  production resolution (rms in the band; that run was not longer). Twice as many radial cells keep it;
- the HLLE Riemann solver (`hydro/rsolver = hlle`) does not make it; LHLLC makes it stronger.

So it comes from HLLC, the default Riemann solver, at this lateral resolution, not from the radiation.
Use more lateral cells before reading velocities in such a layer.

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
A step's passes end when none changes a cell's energy by more than `newton_conv_max` = 1e-8 of its budget (the
code's default, not named in the decks); a step takes 5 % longer than with 1e-7 for m35mms, 0 to 9 % for the others.

**The initial state.** Each of the four decks names in its header the column file that the production runs
start from, and its md5 sum. That of `prod/bsg` is `star3d_data/bsg209_ic.txt`; the other three are not part
of the release. A column is a text file with one row
per radius, in cgs: r, rho, internal energy density, radiative flux F_r, radiation energy density E, and
often two more, T (then the gas energy is taken from it, `star_ic_eint_from_t`) and the convective share of
the flux (read with `mlt_flux_frozen = true`). It has to reach below `x1min` and be in hydrostatic balance with the deck's own gas and opacity
tables. [tools/ic_star](../../tools/ic_star/README.md) makes one from a MESA profile, or from L, M and the
effective temperature, with a deck block to go with it:

```bash
cd tools/ic_star
python3 make_star_ic.py specs/bsg.yaml --out out/bsg   # writes ic_<name>.txt, deck_<name>.athinput
```

Then set `star_ic_file` to that file. The result is a column of the same kind, not the production runs' file
byte for byte.

**t9l62 starts from its settled column.** A column without convection, or with a mixing-length guess of it, is
not the state this star settles to: such starts gave out up to 1.5 times the light that enters, in a burst at
5 - 6e5 s. The deck's column comes from a run of a patch of the star (0.39 x 0.39 rad, 64 x 64 cells) that had
convected for 2e6 s: its mean entropy as a function of the mass above, over 2.02 - 2.19e6 s, in hydrostatic balance; the
convective flux is what the column's own light does not carry, inward below the convective layer. With
`mlt_flux_frozen = true` the source terms carry that flux at first, `mlt_closure = adaptive` takes off what the
gas carries, and the share left to them goes to 0 at 4.1e5 s (`mlt_ramp_shape = growth`, [KEYS.md](KEYS.md)). On the patch
two seeds stay within 0.91 - 1.12 of the light that enters to 1.2e6 s, the end of the test; 0.91 comes just after 4.1e5 s, and two long
runs that have settled swing between 0.92 and 1.18. The convection's longest waves are cut by the patch
(l of 16 and more fit), so the column of the full star may differ; then it settles again, at a cost of about 4 - 5e5 s.

## 6. The lines of light: settings for each kind of star

The light travels along long lines that all cells share (`ray_lc_*`, [KEYS.md](KEYS.md)). The code's
defaults are safe for any star; the decks name what is chosen for theirs.

| star | decks | `ray_lc_ang` | lines from each base cell | `ray_lc_past` |
|---|---|---|---|---|
| hot stars (m35mms, m35zams, bsg) | `prod/m35mms`, `prod/m35zams`, `prod/bsg`, `star_m35mms`, `star_bsg` | 0.3 (default) | 12 x 8 = 96 (default) | not named (0) |
| t9l62 | `prod/t9l62`, `star_t9l62` | 0.3 (default) | 96 (default) | not named (0) |
| red supergiant | `star3d_cs` | 0.3 | 24 x 8 = 192 (`ray_lc_nc = 24`, `ray_lc_npsi = 8`) | not named (0) |

- `ray_lc_ang` is the angle between the lines a cell sees near its horizon: 0.3 is the
  default, and every price below is for it.
- `ray_lc_past` is not named in the decks of the four stars: with 0, the code's default, the light of each past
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
  | m35mms | 0.020 | 0.11 | 2.4e-4 |
  | bsg | 0.080 | 0.31 | 3.5e-5 |
  | m35zams | 0.45 | 2.9 (7e-7 of E) | 2.4e-7 |
  | t9l62, three ranges of shells | 0.19, 0.070, 0.004 | 0.68, 0.31, 0.056 | |

  A run may go from 0 to 1 at a restart, not back.
- The red supergiant takes twice the lines from its base. A step then costs 5 % more (1.67 against
  1.60 s, 64 x 64 cells a panel, two H200).
- `ray_lc_old = 0` (steady light, not named in the decks: 3, stored light) lets light cross the grid at
  once in the closure; the moment equations keep dE/dt and dF/dt. Not for light fronts such as a shock
  breakout. A step takes 17 % (m35mms), 25 % (bsg), 15 % (m35zams) and 19 % (red supergiant) less time
  than with stored light (measured with `ray_lc_past = 3` on the hot stars), and 1.5 to 6 GB less GPU memory. Over 10 to
  12 quiet steps the luminosity at the top is the same to 1e-6; longer runs have not been compared.
  `ray_lc_past` then has no effect.

GPU memory with stored light on four H200 (143 771 MiB each): the peak of the fullest card. t9l62: 4 to 16 steps
of an evolved star with its deck's `ray_lc_hold = 4`; from 9.67 s down also with the checkpoint of a retried
step in the host's memory, as its deck names it. The other stars were measured with `ray_lc_hold = 1` and
before a later saving of memory: they should need no more than this.

| star | cells | step dt [s] | from the start, 5 steps [MiB] | evolved, 18 steps [MiB] |
|---|---|---|---|---|
| t9l62 | 535 x 256 x 512 | 43.5 | | 90 310 |
| t9l62 | 535 x 256 x 512 | 21.8 | | 96 626 |
| t9l62 | 535 x 256 x 512 | 9.67 | | 108 148 |
| t9l62 | 535 x 256 x 512 | 6.84 | | 121 124 |
| t9l62 | 535 x 256 x 512 | 5.5 | | 131 870 |
| t9l62 | 535 x 256 x 512 | 4.83 | | does not fit: the run stops |
| m35mms | 380 x 256 x 256 | 12.0 | 34 919 | 33 551 |
| m35mms | 380 x 256 x 256 | 6.0 | | 33 797 |
| bsg | 272 x 256 x 256 (layers, 161 MeshBlocks of 16 x 64 x 64) | 170 | 24 447 | not measured |
| m35zams | 424 x 128 x 128 | 3.48 | 14 441 | 13 309 |
| red supergiant (`star3d_cs`, 192 lines) | 6 x 548 x 32 x 32 | 1012 | 14 455 | |
| the same | 6 x 548 x 64 x 64 | 1012 | 32 939 | |
| the same | 6 x 548 x 128 x 128 | 1012 | 104 085 | |

**On four such cards t9l62 with stored light runs down to a step of 5.5 s**, at 2.08 s of wall time a step (2.04 s at
a step of 10.9 s). A shorter step stops with an out-of-memory message (`lc_lag`); [LC.md](LC.md), Known limits.

`star_t9l62` names `ray_lc_ang = 0.3` alone.
`star3d_cs_small` (the tests' star) and `star3d_sp` name none of these.
