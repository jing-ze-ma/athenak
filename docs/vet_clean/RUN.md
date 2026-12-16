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

Templates: `inputs/stars/star_bsg.athinput`, `star_m35mms.athinput`,
`star_t9l62.athinput`. They name only the star and what differs from the defaults (the start of the log lists
both). They need:

1. a binary built with `-D PROBLEM=star_vet` (see [BUILD.md](BUILD.md));
2. the opacity tables and initial-condition profiles named by the `star_opac_table`,
   `star_planck_table`, `star_ic_file` (and for the BSG `star_ic_profile_file`) keys. Replace
   `TABLES/` with the directory that holds them. The tables are not in the repository.

Typical launch, one MPI rank per GPU:

```bash
srun -N 2 -n 8 --gpus-per-node=4 env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 \
  ./athena -i star_t9l62.athinput -d run_t9l62 time/tlim=...
```

The decks use MeshBlocks of 128 x 128 lateral cells spanning the whole radial range (one
MeshBlock along r, which tile mode requires): the BSG deck is 256^3 cells in 4 MeshBlocks, the
m35mms deck 336 x 256 x 256 in 4, the t9l62 deck 512 x 256 x 512 in 8. To use more GPUs, make the lateral
MeshBlock smaller and set `<mesh>/layout_tile` to the new lateral MeshBlock size. A run
with tiles of N x N cells gives the same answer, bit for bit, for every layout of whole-tile
MeshBlocks. Different N give answers that differ at the solver tolerance.

On a 3-D spherical-polar wedge the ray set is turned to have a mirror plane on the wedge
centre and the walls are mirror-paired, for any width; a set turning about z needs a wedge of
whole azimuthal periods of the set (GL 7 x 18: 20 deg), else the run stops with a FATAL.

The templates name `<rad_vet>/verbose = 1`, which prints the per-solve `CLEAN`
diagnostic lines (useful context for any `CLEAN WARNING`); your own decks can leave it at the
default 0 ([OUTPUTS.md](OUTPUTS.md), section 4.2).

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
file stores, so such a file cannot be restarted. The headers of the production restart files
on viper (RSG, HG, HG262, R136) and of the five runs at Caltech were checked: none holds the
key; those on Raven were not checked (maintenance).

### Size of the restart and snapshot files

- With `-D Athena_VET_RAY_FLOAT=ON` (production) the arrays that are float in memory (the
  ray intensities of the last two steps and the closure history) are written as float. This
  is exact. The new code still reads the files written before this change, and a double build
  reads a float file exactly and goes on in double. **It does not work the other way round:
  binaries older than commit 225493b88 cannot read a restart file that a float build of the
  new code wrote.** They stop with "the <rad_vet> sdirk2 header of this restart file is
  broken". The file is not damaged: restart it with a newer binary.
- Ray sets held in 5 bytes per value go out in 5 bytes (also exact). Binaries without this form,
  including 225493b88, stop at such a file with the same message.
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
  change. The variables in `round_exact` (default `dens,eint`) stay exact: take gradients and
  small differences from those. The file header names the bits and the exact variables
  (`round_bits`, `exact_vars` in `bin_convert.read_binary`).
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
