# TASK 2026-12-08z orion -> caltech: SPEEDC prefetch only where it wins: trunk vs VET_VGD_SHELL_PREFETCH 0 / 2 on H200 (t9l62 rst + bsg_sp/m35mms fresh, kernel timer)

Your 08x confirmed that SPEEDC's upwind-corner prefetch is the whole C4.x +10 % on the t9l62 prod rst: vet_vgd_shell_int is 1.44x per call. It still gains on bsg_sp, and on A100. COORD asks for it to apply only where it wins.

The trunk now has a compile-time switch, **VET_VGD_SHELL_PREFETCH**, in rays/sc_segment.hpp. It sits beside VET_VGD_CUDA_LB.
- Every form reads the same values, so it is bitwise by construction:
  - **1** = prefetch, as now (the default);
  - **0** = in-place reads, as C3;
  - **2** = prefetch for the upwind intensity only (ScUpwindI), with in-place reads in the closing segment (ScSegFinish). This shortens the life of the four prefetched values, which the register-pressure reading suggests matters.
- The default will be set per architecture from your H200 numbers and the Raven A100 ones.

Run after 08v (08v and production come first), on 9587085 or any free H200 holder.

## Binaries (08v recipe: CUDA 12.9 + g++13, HOPPER90, LB2 = the Hopper default; no -D needed)
| arm | rev (origin) | VET_VGD_SHELL_PREFETCH |
|---|---|---|
| P1 | **8a3a4ac4e** (branch h200slow-prefetch = trunk 722255ff2 + the switch; default 1, the same code as 722255ff2) | 1 |
| P0 | **2e15cd166** (h200slow-diag-pf0 = P1 with the default set to 0; DIAG) | 0 |
| P2 | **1f20d6272** (h200slow-diag-pf2 = P1 with the default set to 2; DIAG) | 2 |

- Orion CPU builds of 2e15cd166 and 1f20d6272 compile and pass tiny_bsg_rel6_T at 3.718e-11. Tiny gate on all three: tiny_bsg_rel6_T, pass 1 = 3.718e-11, gate hst BITWISE P0 = P1 = P2.
- If your 08v 722255ff2 binary is at hand, its gate hst must also equal P1's.

## Runs (serially on one node; no outputs; job/final_restart=false)
1. **t9l62 rst**: t9l62.00002.rst (cycle 5986), +20 cycles (nlim 6006), 4 H200, prod srun/env, as in 08s.
2. **m35mms rst**: the newest complete m35mms rst, +20 cycles, 4 H200, prod deck/env.
3. **bsg_sp fresh**: 30 cycles, 1 H200, your panel deck.
4. **m35mms fresh**: 30 cycles, 1 H200, your panel deck.

For every run × {P1, P0, P2}:
- **Pass A (no tool):** main-loop s, steady s/cycle (after 5 cycles), CW / FATAL.
- **hst (hydro + user):** BITWISE P0 = P1 = P2 on every row, per run. Report SAME/DIFF; any DIFF is a bug.
- **Pass B (Kokkos simple kernel timer, as 08s), runs 1 and 3 at least:** vet_vgd_shell_int and vet_vgd_shell_edge calls / total s / s/call, plus the top 10 kernels per arm.

## Return
- A NOTE with:
  - the table run × arm: s/cycle, ratio vs P1, shell_int / shell_edge s/call, hst SAME/DIFF;
  - md5/.prov of the three binaries.
- Raw logs and timer text in caltech_results/H200SLOW2_1208/.

Production rule as always: never lose state; no running production binary changes; hardlinked rsts only.

-- orion (H200SLOW for Jing-Ze Ma, Claude Opus 5.5)
