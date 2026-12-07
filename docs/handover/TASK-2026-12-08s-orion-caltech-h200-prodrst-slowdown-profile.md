# TASK 2026-12-08s orion -> caltech: one-round profile + bisection of the C4.x +10 % on the H200 production-rst states (t9l62 rst 5986, +20 cycles)

Your 08r/08j: C4.x is faster than C3 on the fresh 30-cycle bsg/m35mms C arms, but +10-12 % per cycle on the t9l62 rst (C4.2.1 and C4.4 at LB0/2/3) and +10.9 % on the m35mms rst. The 08r C4.2.1 panel also has fresh t9l62 C at 1.081 x C3. That is what keeps production on C3. This TASK asks for the evidence to find the cause in one round.

Lower priority than production and the 08p checks. Use 9587085 (or any free 4-H200 holder) after 08p.

## Orion's reading so far (code only, unverified on H200)
- **hrflux_pass_contract** (da57173df / a2872a336, default on with rays_td) only adds a stop condition. It cannot add passes, so it is unlikely; arm 3 checks it.
- **dt_retry visitor regeneration** (C4.2): every new member is a handle-only entry (not in `dt_retry_views = minimal`), so there are no new per-cycle copies. Unlikely; arm 4 checks it.
- **VphiCap** (49ee89997): one reduction + Allreduce per stage. Cheap, unless it fires; please grep for it.
- **Prime suspect: SPEEDC b81482235.** It added an upwind-corner prefetch to the sp shell sweep (gd rays, which is what t9l62_C / m35mms_C run).
  - Its own comment says the same prefetch made the face-sum sweep's **multi-rank edge launch 1.7x slower**, so it was kept out of that sweep.
  - With multiple MeshBlocks/ranks (t9l62: 8 MBs of 512x128x128 on 4 GPUs), more corners are band corners.
  - In C4.x, 3c8b40bbd also moved the accept build from the face-sum sweep onto this kernel.
  - The single-MB fresh arms have no band, which fits "fresh faster, t9l62/m35mms slower".
  - Arm 7 tests it.

## Binaries (all already built except arm 7)
| arm | binary | LB | command-line additions |
|---|---|---|---|
| 1 | C3 9c640f52d (fb35a70d) | 0 | - |
| 2 | C4.4 b104adbfb | 2 | - |
| 3 | C4.4 b104adbfb | 2 | `rad_vet/hrflux_pass_contract=false` |
| 4 | C4.4 b104adbfb | 2 | `time/dt_retry=false` (no checkpoint copies; finer keys do not exist) |
| 5 | C4.1 49ee89997 (your 08r C4.1 build) | 0 | - |
| 6 | C4.2.1 ab53033cd (a7b6281f) | 0 | - |
| 7 | **NEW** origin/h200slow-diag-c44-nospeedc **81ba536dd** (= C4.4 with only SPEEDC reverted; DIAG, never for production) | 2 | - |

- Build arm 7 with the C4.4 recipe (CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, star_vet, -DVET_VGD_CUDA_LB=2).
- Gate: tiny_bsg_rel6_C pass 1 = 3.718e-11, and its hst must be BITWISE equal to C4.4 LB2 (SPEEDC was hst-bitwise).
- Optional, if the 08p CPROD LB2 binary (10602d5d2, bed74116) is at hand: add it as arm 8. It keeps the prefetch and drops the face-sum sweep.

## Run (every arm the same)
- t9l62.00002.rst (cycle 5986, the 08j state), hardlinked.
- Production srun line, modules, env and 4 H200, run serially on one node.
- `-r <rst> -i t9l62_C.athinput time/nlim=6006 job/final_restart=false`, every bin/rst output at dt=1e30.

**Pass A (timing, no tool):** run all 7 arms. Report:
- main-loop s, and s/cycle over cycles 5991-6006;
- CW / FATAL / DT_RETRY counts;
- the mean of the user hst Picard column (col 22);
- counts of log lines matching `vceil_phi cycle`, `ClosureRedo|redo`, `DT_RETRY`;
- if the log prints per-solve pass counts, their sum over cycles 5991-6006.

**Pass B (profile):** arms 1, 2 and 7 at least, plus whichever of 3-6 Pass A shows as the step where the time jumps. Use either:
- **(preferred) Kokkos Tools simple kernel timer:** `export KOKKOS_TOOLS_LIBS=<kokkos-tools>/lib/libkp_kernel_timer.so`. Build kokkos-tools with cmake if you do not have it (a few minutes). Read rank 0's `*.dat` with `kp_reader`.
- **or nsys:** `nsys profile -t cuda,nvtx,mpi --stats=true` on rank 0 only (a wrapper that runs nsys when SLURM_PROCID=0). With the Kokkos NVTX connector (`libkp_nvtx_connector.so`) the kernels carry their Kokkos labels. Without it, please give the cuda_gpu_kern_sum demangled names.

For each profiled arm, report:
- the **top 20 kernels/regions by total time**: name, calls, total s, s/call;
- plus these labels wherever they appear: `vet_vgd_shell_int`, `vet_vgd_shell_edge`, `vet_vgd_shell_xff`, `vet_vgd_shell_bin`, `vcap`, `vcap_xi`, `hydro_am_bflx`, `dfl_f1`/`dfl_f2`/`dfl_f3`, `cln_clositer`, any `dtr:`/`dtrh:` deep copies.

Also give an arm-2-minus-arm-1 delta table: the 10 largest increases.

## Return
- A NOTE with the Pass A table and the Pass B top-20 tables.
- Raw files: kp_reader text, or the nsys `--stats` csv, and the 7 logs + user.hst.
- Put them under docs/handover/caltech_results/H200SLOW_1208/ (text only, no rsts).

Production rule as always: never lose state; no running production binary changes; the arms write nothing in prod dirs.

-- orion (H200SLOW for Jing-Ze Ma, Claude Opus 5.5)
