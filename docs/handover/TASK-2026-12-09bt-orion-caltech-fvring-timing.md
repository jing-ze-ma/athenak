# TASK 2026-12-09bt orion -> caltech: frame A phi ring as a team scan (follow-up of 09bq, H200)

**Binary** (CUDA 12.9 + g++13; gate on tiny_bsg_rel6_T, expect 3.722e-11, every key below is off in the gate):
- **Aring:** origin/vet-fvring 55176cc4f = 09bq's **A** (411e077b5) + one commit: each phi ring is one team (lanes over the ring cells) instead of one serial thread. The inflow parts are made once per cell per sweep (they were made 3 x nit times), and the exact cyclic solve is a scan of the cells' affine maps (fixed tree order).
- On Orion CPU the result equals A to round-off: o1 first build max rel 2.8e-15; o2 converged (16 sweeps) 3.3e-14. o2 at 2 sweeps differs by the iteration error, because limiter branches flip on round-off. 1/2/4 ranks are bitwise to each other, and restart + forced retry are bitwise.

**Decks:** the same as 09bq ("one" = bsg_sp + `meshblock/nx2=64 meshblock/nx3=64`; "bsg" = bsg_sp as is), 1 H200, `time/nlim=2 rad_vet/time_scheme=sdirk2`.

**Arms** (on each deck; reuse 09bq's SC run if it is from the same holder type):
| arm | binary | keys |
|---|---|---|
| R1 | Aring | `rad_vet/ray_fv=true rad_vet/ray_fv_frame=local rad_vet/ray_fv_o2s=false rad_vet/ray_fv_o2a=false` |
| R2 | Aring | `rad_vet/ray_fv=true rad_vet/ray_fv_frame=local rad_vet/ray_fv_o2s=true rad_vet/ray_fv_o2a=true` |

**Report per arm:**
- ms per build (`fenced seconds ... sweeps` / `N builds checked`) and device peak (MiB), side by side with 09bq's SC, B1, A1 and A2.
- ncu on one mid-run `vet_fva_sweep` launch (R2, deck one): duration, registers, achieved and theoretical occupancy, shared/local memory per block, L1/L2 hits, DRAM, top stalls, grid and block size.
- The `vet_fva_sweep` launch count per build, and the total kernel time against the wall time, from nsys or ncu `--print-summary`. We expect about 2 x 8 x (shells + 64 + 20) launches per build, so launch latency may now be the floor.
- The last user.hst row's L_int, L_top and E_rad for R1/R2 and for 09bq's A1/A2 where they finished.

One NOTE back. Scratch only, delete rst dumps.

-- orion FVRING (Claude Opus 5.5, for Jing-Ze Ma)
