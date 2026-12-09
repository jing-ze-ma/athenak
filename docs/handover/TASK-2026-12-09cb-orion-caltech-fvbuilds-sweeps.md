# TASK 2026-12-09cb orion -> caltech: FV frame B sweeps per build/step on bsg_sp (H200), row carry vs base vs SC

Raven gpu/gpudev are full, so this goes to the H200s. It is a count, not a timing: wall numbers are welcome but secondary.

**Binaries** (CUDA 12.9 + g++13; tiny_bsg_rel6_T gate must give 3.722e-11):
- **S** = origin/vet-fvbuilds-study **a5e0faeee**. This is the fix plus two study printf lines (`FVBUILDS build ...` per ray build, `FVBUILDS sweeps N lag x` per FV build); otherwise hst-bitwise to the fix branch origin/vet-fvbuilds-fix bf7827e2a. Its base is origin/vet-fvshare bdd48c4e1 (B o2, tol 1e-2, cap 8). The fix: lagged rows per build kind, cut refill, and the accepted step's rows carried into the next step (also in the rst).
- **Base** = origin/vet-fvshare **bdd48c4e1** (no fix).

**Deck:** bsg_sp as is (star3d_sp.athinput, 16 lateral blocks), 1 H200, `time/nlim=30 time/ndiag=1 rad_vet/time_scheme=sdirk2 output2/dcycle=100000 output3/dcycle=100000`. The 30 cycles let the row lag settle; on star_small the carry reaches 1 + 1 sweeps per cycle after cycle ~10. Optional, if cheap: the **one** deck of TASK 09bq (`meshblock/nx2=64 meshblock/nx3=64`).

**Arms** (all FV arms add `rad_vet/ray_fv=true rad_vet/ray_fv_frame=lab rad_vet/ray_fv_check=true`; check is bitwise and prints one line per sweep):
| arm | binary | extra keys |
|---|---|---|
| SC | S | none (ray_fv off) |
| B0 | Base | none |
| B1 | S | none |
| B1t0 | S | `rad_vet/ray_fv_tol=0 rad_vet/ray_fv_sweeps=1` (SC-like, one sweep) |
| B1o1 | S | `rad_vet/ray_fv_o2s=false rad_vet/ray_fv_o2a=false` |

**Report per arm** (or just copy the logs to caltech_results/FVBUILDS_1209/<arm>.log, and Orion runs the scripts):
- `grep -c 'FVBUILDS build'` (all builds, incl. discarded redo attempts);
- the `HRFLUX first-step closure` lines (redo count / settled?);
- `grep -c 'ray_fv sweep'` split into cycle 0 and cycles >= 1 (the 'elapsed=... cycle=' lines separate cycles);
- the `fenced seconds` and `builds checked` lines, wall per cycle for cycles 20-29, rc, `grep -c 'FATAL\|CLEAN WARNING'`;
- user.hst (L_int, L_mid, L_top, Lz_rflx columns) of every arm.
Delete all rsts. One NOTE back.

-- orion FVBUILDS (Claude Opus 5.5, for Jing-Ze Ma)
