# Running the VET scheme

## 1. A first run (CPU, one minute)

The test decks in `tests/vet_clean/decks/` are complete, small inputs. The closed rotating
scattering shell on a 3-D spherical-polar wedge is a good first run:

```bash
mkdir -p run/shell && cd run/shell
OMPI_MCA_hwloc_base_binding_policy=none OMP_NUM_THREADS=4 \
  ../../build_cpu/src/athena -i ../../tests/vet_clean/decks/shell_sp.athinput
```

It runs 40 cycles in about 15 s and writes:
- `sp.hydro.hst` (gas totals) and `sp.user.hst` (the energy and angular-momentum budget,
  see [OUTPUTS.md](OUTPUTS.md));
- `bin/sp.vet.*.bin` (radiation E and F) and `bin/sp.hydro_u.*.bin` (gas conserved
  variables), readable with `vis/python/bin_convert.py` or `tests/vet_clean/vett.py`.

Any key can be changed on the command line, `block/key=value`, for example
`time/nlim=100 mesh/nx1=64 meshblock/nx1=64`.

The log ends with a summary of the radiation solver (solves, iterations, fallbacks, floor
clips); [OUTPUTS.md](OUTPUTS.md) explains which lines matter. A healthy run prints no
`CLEAN WARNING` line.

## 2. Production star runs

The four production decks are in `inputs/stars/prod/`. They name only the star and what differs
from the defaults (the start of the log lists both).

| deck | star | mesh (r x theta x phi) | MeshBlocks | inner boundary |
|---|---|---|---|---|
| `t9l62.athinput` | T = 9 kK, log L/Lsun = 6.2 envelope | 535 x 256 x 512 | 8 of 535 x 128 x 128 | 23 attached cells |
| `bsg.athinput` | 20 Msun blue supergiant, 20-80 Rsun | 320 cells along r in three layers of 128^2, 256^2, 128^2 | 44 of 64^3 | damping inside the grid |
| `m35mms.athinput` | 35 Msun, middle of the main sequence | 380 x 256 x 256 | 4 of 380 x 128 x 128 | 44 attached cells |
| `m35zams.athinput` | 35 Msun, zero-age main sequence | 424 x 128 x 128 | 4 of 424 x 64 x 64 | 40 attached cells |

The layers, the attached cells, the damping and the start are explained in
[SCHEME.md](SCHEME.md), sections 3 and 4. All four run `ray_jiang_lean`, the default ray
scheme on 3-D spherical polar (126 local directions, [RAY_JIANG.md](RAY_JIANG.md)), start with
`star_ic_balance_pin = anchor`, `star_ic_aref_share = true` and three `star_ic_equil` rounds, switch
`face_in` and `ray_slope` on ([SCHEME.md](SCHEME.md), section 2),
and keep their state on the GPU (`rays_td_old = device`, `time/dt_retry_host = false`). The launch
build has `-D Athena_VET_RAY_FLOAT=ON`. All four write packed restart files. t9l62 also writes its snapshots packed and, except density and
internal energy, rounded to 14 bits (below).

`inputs/stars/star_bsg.athinput`, `star_m35mms.athinput` and `star_t9l62.athinput` are older
templates of the same stars, without attached cells, damping or layers.

The decks need:

1. a binary built with `-D PROBLEM=star_vet` (see [BUILD.md](BUILD.md));
2. the opacity tables and initial-condition profiles named by the `star_opac_table`,
   `star_planck_table` and `star_ic_file` keys: replace `IC_FILE` and the table paths by your
   copies. The files are not in the repository; each deck's header names its initial-state file
   and the md5 sum.

Typical launch, one MPI rank per GPU:

```bash
srun -N 2 -n 8 --gpus-per-node=4 env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 \
  ./athena -i t9l62.athinput -d run_t9l62 time/tlim=...
```

In t9l62 and the m35 decks one MeshBlock spans the whole radius; bsg has five MeshBlocks along r
and names `layout_tile_x1 = 64`. To use more GPUs, make the lateral
MeshBlock smaller and set `<mesh>/layout_tile` to the new lateral MeshBlock size. A run
with tiles of N x N cells gives the same answer, bit for bit, for every layout of whole-tile
MeshBlocks. Different N give answers that differ at the solver tolerance.

On a 3-D spherical-polar wedge the ray set is turned to have a mirror plane on the wedge
centre and the walls are mirror-paired, for any width; a set turning about z needs a wedge of
whole azimuthal periods of the set (GL 7 x 18: 20 deg), else the run stops with a FATAL.

`<rad_vet>/verbose = 1` prints the per-solve `CLEAN` diagnostic lines (useful context for any
`CLEAN WARNING`); the production decks leave it at the default 0 ([OUTPUTS.md](OUTPUTS.md), section
4.2).

On the first cycle the code relaxes the radiation field to its steady state in the initial
gas (`steady_init = steady`). The log line `clean_init steady pass 1 ...` is a convenient
fingerprint: a new binary, machine or compiler must reproduce it to a few digits.

### Restarts

A restart (`-r file.rst`) reads the whole input deck that is stored in the restart file.

> **Rule: any key you do not give on the command line of a restart takes the value stored
> in the restart file, not the code default.**

This bites when a deck or the code default changed since the restart file was written. Check
the start of the log: it lists the `<rad_vet>`, `<hydro>`, `<mhd>`, `<time>` and `<mesh>` keys
that differ from their default, with where each value came from. A restart of your own run
with an unchanged deck needs no extra keys. Restart files of older codes are not supported
(the run stops: start fresh; [KEYS.md](KEYS.md), "Removed keys").

Restarts are bitwise: N cycles straight and N/2 + restart + N/2 give identical output (the
`restart_*` tests check this). The restart file holds every piece of solver state that
carries from step to step (the stage slopes, the ray-closure history, the ledgers).

**`<job>/recipe` is removed.** A deck, command line or restart file that names it stops with a
FATAL; the fresh defaults are the only default set. A deck cannot remove a key that a restart
file stores, so such a file cannot be restarted.

### Size of the restart and snapshot files

- A restart file of the whole t9l62 star has 108 GB with `-D Athena_VET_RAY_FLOAT=ON` (after 6
  steps; 60 GB at step 0); a file of an earlier double run had 198 GB. Most of it is the ray
  intensities of the last two steps. Packed (`compress = true`), evolved pieces of
  the star had 0.41 of the plain double size with that build, and 0.69-0.70 in double.
- With `-D Athena_VET_RAY_FLOAT=ON` each array is written as it is held in memory: the ray
  intensities and the kept closure moments in 5 bytes per value, the rest in double. This is
  exact, so the restart is bitwise. A double build of the same code reads such a file and goes on
  in double.
- **Do not go the other way.** A double file read by the `ON` build is rounded at the start, without
  a message. Binaries without the 5-byte form (before commit ff2302048) stop at a file of the `ON`
  build with "the <rad_vet> sdirk2 header of this restart file is broken". The file is not damaged:
  restart it with a newer binary.
- `<outputN>/compress = true` (for `file_type = rst` and `bin`; off unless named) writes a
  packed file: lossless, each block of about 4 MiB with its own checksum. A run reads a
  packed restart file as any other. Packed `.bin` files (first line `version=1.3`) are read by
  `vis/python/bin_convert.py` and `plot_slice.py`; any other reader needs the plain file:
  `python vis/python/athpack.py in.bin out.bin` (the same for `.rst`).
  `python vis/python/athpack.py --compare a.rst b.rst 64` tells whether two restart files, plain
  or packed, hold the same MeshBlock records (64 processes; any file size).
- `<outputN>/round_bits = 14` (only `file_type = bin`; off unless named) keeps 14 of a float's
  23 mantissa bits (rounded to nearest: relative error at most 3.1e-5), which `compress` then
  packs much better. **This is lossy**, but only in the file: the run and its restarts do not
  change. (The t9l62 deck does this: its snapshots have 1/3 of the size.) The variables in
  `round_exact` (default `dens,eint`) stay exact: take gradients and
  small differences from those. The file header names the bits and the exact variables
  (`round_bits`, `exact_vars` in `bin_convert.read_binary`).
- A full restart file of a fresh t9l62 (3 steps) on 4 H200 shrank from 107.57 to 66.89 GB and was written in 89 s instead of
  108 s; the run restarted from it was identical. An evolved star packs less well.
- The packing uses the cores the rank may run on (at most 16): give each rank several cores.

### Time step and retries

`time/dt_retry = true` (production) lets a step that fails its checks (no convergence, a
negative energy) be repeated with a smaller dt (`time/dt_retry_fac*`). The cut dt is a cap
that doubles per accepted step (`dt_retry_regrow`) until the CFL dt is reached; if a step
fails again within the episode (until dt is back at the first failed dt), that episode is
capped at 1.25x per step (`dt_retry_regrow_slow`).
The retry is bitwise: a retry with factor 1 repeats the same step exactly (the `dt_retry`
test). Each retry prints a `DT_RETRY cycle=...` line and a CLEAN WARNING, each capped cycle
a CLEAN NOTE.

## 3. Keys

[KEYS.md](KEYS.md) lists the keys a user sets, with meaning, default and production value,
the restart rule and the removed keys.

## 4. Checking a run

- Energy: see "Checking energy conservation" in [OUTPUTS.md](OUTPUTS.md).
- `CLEAN WARNING` lines and the end-of-run summary: [OUTPUTS.md](OUTPUTS.md).
- The test suite: `tests/vet_clean/run_tests.sh --exe <binary> --quick`.

## 5. Why is my run slow? (the time step)

```bash
grep -A3 "dt COLLAPSE" log | tail -20
```

When dt drops sharply the run prints a `### dt COLLAPSE` line with the hydro (or MHD) cell
that sets dt, its r, rho, T, pressure, sound speed and velocity (`Mesh::NewTimeStep`,
`mesh/mesh.cpp`). If that cell sits at the poles or in hot floor gas, change the mesh or the
floors there rather than the radiation keys.

## 6. GPU memory on spherical-polar wedges

The stored ray intensities are most of the memory ([SCHEME.md](SCHEME.md), sections 5 and 6). If
a star does not fit, in this order (1 and 2 change no bit of the result):

1. `time/dt_retry_host = true`: the checkpoint for a retried step in the host's memory;
2. `rad_vet/rays_td_old = host`: the older of the two kept ray sets in the host's memory;
3. more GPUs with smaller lateral MeshBlocks (`layout_tile` with them: a round-off change);
4. a build with `-D Athena_VET_RAY_FLOAT=ON`, chosen at the start of the run.

If an A100 run with `vet_gd` on a spherical-polar wedge stops with an out-of-memory error
(often at a ray-cut change, `vet_vgdgb_keep`), name

```
<rad_vet>
vet_gd_band_ring = true
```

It lends the band intensities per shell from a few wide slabs instead of keeping every
shell's band: the same results bit for bit, less memory, a few per cent slower. Unnamed, it
is on where it applies (also on the raw global band and with several MeshBlocks along x1);
the cubed sphere with several MeshBlocks along x1 has none (naming it there is FATAL).
