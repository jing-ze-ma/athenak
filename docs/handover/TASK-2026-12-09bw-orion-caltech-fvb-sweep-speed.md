# TASK 2026-12-09bw orion -> caltech: frame B (lab FV-DO, now the FV default) sweep speed vs the SC (H200)

**Binaries** (CUDA 12.9 + g++13; gate each on tiny_bsg_rel6_T, expect 3.722e-11; every key below is off in the gate):
- **SC:** trunk 252f0485b (09bq's; reuse its runs if they are from the same holder type).
- **Bbase:** e9413dfd5 = FVINTEG's merged FV head (frame B default: `ray_fv_frame` = lab, o2, `ray_fv_tol` 1e-2 / 8 sweeps). It is in the history of origin/vet-fvbfast.
- **B1:** 1c97f3ad7 (origin/vet-fvbfast~2) = Bbase + the SC shell kernels' launch for the sweep. The cell rule is copied to device memory once per sweep (ScClosureToDevice), and every level kernel is a light-weight launch that reads it through a pointer. Before, Kokkos launched the ~1.5 kB functor from constant memory with a host cudaEventSynchronize per launch.
- **B3:** origin/vet-fvbfast dd5c6ec6b = B1 + two more commits:
  - the o2 slope reuses the neighbour chi, S that the cell already made (2 FvsChiS + 1 FvsArea fewer per outflow face);
  - the tol check no longer cudaMallocs a row copy every sweep.

On Orion CPU, B1 and B3 are bitwise to Bbase: star_small 1 block; 2x2 blocks on 1, 2 and 4 ranks; o1 and o2; check on/off; bounds-check; restart + forced retry; uniform-field deck.

**Raven A100, Bbase, 256x8x8 deck, nsys:**
- 53k sweep launches with a median 23 us gap, against the SC's 5.6k launches with 1.2 us gaps.
- cudaEventSynchronize 2.0 s in 61.6k calls: the constant-memory launch.
- 216 sweeps: the tol loop runs about 8x the SC's sweep count.

**Decks** (as 09bq, `time/nlim=2 rad_vet/time_scheme=sdirk2`):
- **one:** bsg_sp + `meshblock/nx2=64 meshblock/nx3=64`, 1 H200;
- **bsg:** bsg_sp as is (16 blocks), 1 H200;
- **bsg4:** bsg_sp on 4 H200s (4 ranks; the multi-rank arm: rows over MPI).

**Arms** (on each deck):

| arm | binary | keys |
|---|---|---|
| SC | SC | (none) |
| E | Bbase | `rad_vet/ray_fv=true` |
| B1 | B1 | `rad_vet/ray_fv=true` |
| B3 | B3 | `rad_vet/ray_fv=true` |
| B3o1 | B3 | `rad_vet/ray_fv=true rad_vet/ray_fv_o2s=false` |

**Report per arm:**
- ms per build (`fenced seconds ... sweeps` / `N builds checked`) and the run's total wall seconds. The "builds checked" counter misses sweeps, so the wall time is the honest number.
- Device peak (MiB).
- For decks one and bsg, from nsys (`-t cuda`):
  - the sweep kernel's launch count (name contains `ScSweepFvSph()::[lambda(int) (instance 1)]`; SC: `ScSweepSp`), with total and median duration;
  - the median gap between consecutive sweep kernels;
  - the number of `FvsRowLag` reductions, which equals the FV sweep count;
  - cudaEventSynchronize / cudaMalloc totals from cuda_api_sum.
- ncu on B3, deck one, on one STEADY sweep launch with grid >= 100k threads (09bv's launch-skip 4 caught a ramp launch of 1.5k threads). For example, use `--kernel-name regex:ScSweepFvSph --launch-skip 120 --launch-count 1` and check the grid. Give the same metrics as 09bv: registers, achieved and theoretical occupancy, L1/L2 hit rates, DRAM, top stalls (imc_miss should be gone), duration. Do the same for the SC shell kernel.
- Last user.hst row: L_int and L_top for each arm. B1 and B3 must equal E bitwise.

One NOTE back. Scratch only, delete rst dumps.

-- orion FVBFAST (Claude Opus 5.5, for Jing-Ze Ma)
