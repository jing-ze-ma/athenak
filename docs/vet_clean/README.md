# The VET radiation scheme in AthenaK

The grey radiation-hydrodynamics scheme of `src/rad_vet/` (`<rad_vet>/scheme = clean`):
two-moment radiation transport with the energy density on cells and the flux on cell faces,
closed by a variable Eddington tensor from time-dependent short-characteristic rays, integrated with
an IMEX SDIRK2 scheme (implicit radiation and gas-radiation exchange, explicit AthenaK
hydrodynamics), in a well-balanced formulation for stellar envelopes.

Branch: **`prod-clean`**. It is the version that the four production stars (t9l62, bsg, m35mms,
m35zams; decks in `inputs/stars/prod/`) start on, with the lean Jiang ray
([RAY_JIANG.md](RAY_JIANG.md)) on spherical polar.

Properties (wording, mechanism and the test of each: [SCHEME.md](SCHEME.md)):

- energy and mass conserved to round-off (floors paid from the radiation: hydro with
  `eos = general`; with an ideal gas the energy of the floors is only counted);
- angular momentum L_z: exact on spherical polar and the cubed sphere with the L_z ledger, which
  books the small part that the thin gas's fluxes do not return to the gas;
- linear momentum: not conserved in general (the thin share of the cell flux, floor velocity
  rules), and not a discrete invariant on spherical-polar / cubed-sphere meshes;
- density positive by construction; radiation energy by the implicit operator and limiters
  (counted backstops); gas internal energy not by construction (the step is redone, or the
  radiation pays);
- well-balanced: equilibrium envelopes stay at rest to below 1e-8 of the sound speed (fixed ray
  set);
- second order in time (the tests ask for 1.9 on the two finest pairs; measured 1.92 and 1.91
  for E), also
  with scattering and where the gas-radiation exchange is stiff; second order in space where the
  gas is optically thick;
- bitwise restarts and dt retries;
- bitwise across MPI rank counts (dumps, restart files, `hydro.hst`, `user.hst`), and across
  layouts of whole tiles (along x1 with `layout_tile_x1`, and one MeshBlock along x2 with
  theta ray walls);
- CPU and GPU agree to round-off (not bitwise);
- no silent fallbacks: unsupported options are FATAL, handled events print `CLEAN WARNING`;
- Cartesian, spherical-polar and cubed-sphere meshes with one implementation.

| document | for |
|---|---|
| [QUICKSTART.md](QUICKSTART.md) | start here: download, build (CPU, NVIDIA, AMD), check, tests, plots, 3-D stars |
| [SCHEME.md](SCHEME.md) | the method and its properties, how to cite |
| [SCHEME.md, section 3](SCHEME.md#3-layers-finer-and-coarser-angles-along-the-radius) | layers of different resolution along the radius (the mesh refinement of this scheme) |
| [SCHEME.md, section 4](SCHEME.md#4-the-inner-boundary-closed-wall-damping-attached-cells) | the inner boundary: closed wall, damping layer, attached cells, balanced start |
| [SCHEME.md, section 5](SCHEME.md#5-time-dependent-rays) | time-dependent short characteristics: what is swept, stored and restarted |
| [SCHEME.md, section 6](SCHEME.md#6-mixed-precision-the-build-with-smaller-rays) | double and mixed precision: memory, accuracy, what cannot be mixed |
| [RAY_JIANG.md](RAY_JIANG.md) | the production ray scheme on spherical polar (ray_jiang_lean): directions, foot, keys, gates, cost |
| [RAY_LOCAL.md](RAY_LOCAL.md), [RAY_BOOK.md](RAY_BOOK.md) | the fallback ray scheme (ray_local with ray_book_local) and the Cartesian slab's books |
| [WORKFLOW.md](WORKFLOW.md) | flow charts of a step, a stage, the closure and the solve; where to read the code |
| [BUILD.md](BUILD.md) | building on CPU, NVIDIA (CUDA) and AMD (HIP); known-good toolchains |
| [RUN.md](RUN.md) | a first run, the production star decks, restarts, dt retries |
| [KEYS.md](KEYS.md) | the input keys a user sets; the restart rule |
| [OUTPUTS.md](OUTPUTS.md) | history columns, checking energy conservation, `CLEAN WARNING` messages, the end-of-run summary |
| [PERFORMANCE.md](PERFORMANCE.md) | wall times of the star runs, comparison with Athena++ on CPUs, where the time goes |
| [tests/vet_clean](../../tests/vet_clean/README.md) | the test suite |

Quick start (details: [QUICKSTART.md](QUICKSTART.md)):

```bash
git submodule update --init kokkos
tests/vet_clean/run_tests.sh --quick        # builds a CPU binary, runs the quick tests
```

Inputs: `tests/vet_clean/decks/` (small test problems), `inputs/stars/prod/` (the four production
decks) and `inputs/stars/` (two small 3-D stars, older templates).
