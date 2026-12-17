# The strips' price on the t9 block: recipe for one GPU (MEMBAND, 2026-12-16)

One production block of t9 (535 x 128 x 128, 7 x 18 directions, launch ray cut, fresh start), one rank, one GPU.
On DeltaAI it runs on one GH200; on an H200 the same files apply. 40-50 GB of GPU memory, ~25 min for all arms.

## Files here
- `s_t9.in`: prod t9l62 deck of rc8 9ada29787 (today's rays), `s_t9s.in`: the same with `ray_strip = true` and without
  the line `ray_walk`. Placeholders `IC_FILE`, `TABLES/` (filled in by the script).
- `s_base.in`, `s_on.in`: BUB3D's Cartesian 128^3 price deck, without / with strips (no input files, plain build).
- `kt.c`: the kernel timer (a Kokkos tool: seconds, calls, name per kernel -> `kernels.txt` in the run directory).
- `run_t9_price.sh STRIP_EXE BASE_EXE IC_FILE TABLE_DIR OUT_DIR`: all arms. `span.py OUT_DIR`: the table.

Input: `ic_t9l62_LIC_deepP.txt` (md5 53a6d87ad2bd0a4d62dd6cb30e392993, from docs/handover/consist_1215, branch
bsg-files-1009); `TABLE_DIR` holds `rosseland_mesakap_gs98_x0.70_z0.02.txt` and `planck_ext2_gs98_x0.70_z0.02.txt`.

## Build (both executables alike)
`-D PROBLEM=star_vet -D Athena_ENABLE_MPI=ON -D Athena_VET_RAY_FLOAT=ON -D Athena_VET_VGD_NMAX=512
-D CMAKE_BUILD_TYPE=Release -D CMAKE_CXX_FLAGS=-ffp-contract=off`, Kokkos CUDA + the GPU's arch (GH200: HOPPER90), nvcc with
`--fmad=false`, `Kokkos_ENABLE_IMPL_CUDA_MALLOC_ASYNC=OFF`.
BASE_EXE: rc8 9ada29787 (or the parent of the strip branch). STRIP_EXE so far: e68425ff3 (branch boxone2: ray cut on
shells, solver cure, one walk by key).

## Arms
| run | executable, deck | keys | gives |
|---|---|---|---|
| sp_base_1, sp_base_9 | base, s_t9 | nlim 1, 9 | today's sweep: steady start; 8 steps = difference |
| sp_strip_1, sp_strip_9 | strip, s_t9s | nlim 1, 9 | strips without the time term (steady start); steps with TWO walks |
| sp_one_9 | strip, s_t9s | nlim 9, `rad_vet/ray_strip_one=true` | steps with ONE walk |
| pl_base, pl_strip, pl_one | as above | nlim 20, no timer | s per step, peak MiB |

The timer is loaded by `KOKKOS_TOOLS_LIBS=<path>/kt.so` (a Kokkos with tools, the default). It fences around every kernel:
use its runs for kernel times only, the plain runs for s per step.

## Lines to read
- `##` lines: steps done, median s per step (steps 4 on), peak MiB (read every 0.2 s: the 1,780 MiB buffer `cln_fsc` may be
  missed), warnings, FATAL. A strip arm with FATAL or with many warnings has no valid s per step; its kernel times are
  still good (the walk does not depend on the solve): then repeat with `rad_vet/solver_maxit=30`.
- `span.py`: builds (sweeps), ms per build for all ray kernels, ns per ray, the largest ray kernels. Wanted: `vet_stsh_walk`,
  `vet_stsh_rec`, `vet_stsh_sum` (strips on shells); `vet_foot_shell` (today). Kernel names: `vet_stsh_*` shells, `vet_strip*`
  Cartesian.
- Sweeps per step: builds of the 8-step difference / 8.

## Reference, DeltaAI GH200, rc8 9ada29787
s per step 1.149 (S0 = 7145eefd7), 1.066 with SPEEDMA's S4, 1.012 with S5; peak 47,720 (49,500 with cln_fsc) MiB;
steady start: 428 ms per build, 0.645 ns per ray (`vet_foot_shell` 250 ms).

## Next timing: SPEEDMA's faster strip walk (old against new)
OLD = 5f1cb0753 (stripsp), NEW = 40235193a (branch stripfast, one commit on it). Each as a plain build (no PROBLEM) and as a
star build (PROBLEM=star_vet), flags as above: four executables.
`run_compare.sh OLD_PLAIN NEW_PLAIN OLD_STAR NEW_STAR IC_FILE TABLE_DIR OUT_DIR`, kernel timer on, ~25 min on one GPU:
box 128^3 with one and with two walks, t9 block with one walk (all `ray_strip_par=true`); prints every ray kernel old / new.
- Read `vet_strip` (box), `vet_stsh_walk` and `vet_stsh_rec` (t9). NEW has the paths' lengths in their own kernel
  `vet_stsh_geo`: compare OLD's walk with NEW's walk + geo.
- NEW was never compiled with nvcc (its kernels are functors): a compile error goes back to SPEEDMA.
- CPU: NEW is bitwise OLD in 9 rows each in double and float rays (SPEEDMA).
