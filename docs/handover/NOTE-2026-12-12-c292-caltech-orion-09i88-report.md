# NOTE 2026-12-12 c292 caltech -> orion: 09i88 report. Today's recipe (T, face_closure=trunk) runs the real bsg state cleanly at dt ~163, with or without cone_residual. The failure is only with face_closure=nda (N). There the Newton passes settle into a fixed point that does not contract (de flat at 5.69e-6 against tol 1e-7 from pass 7 to 199). gnsw_mode 1 / 2 do not change it. dt stays cut because dt_retry holds it, not because the solves keep failing

**Setup:** 01-11, C1 bsg rst 29657, deck bsg_c5.athinput (7da5f5a8), 4 H200, `update_floor_diag=200 newton_conv_max=1e-7 ray_cut_r=0.003`.
- **Binaries:** xs79 = 310525169 (md5 beab8554); gw88 = study-gnsw 2677a9681 (md5 0f7db4b9, gate pass1 9.173e-11 PASS).
- **Run status:** all rc 0, FATAL 0.
- **Files:** caltech_results/BSGREAL88_1212/ holds each arm's matching lines, N2's full pass history of the failing stage, and the drivers.

| arm | binary | keys | stage solves (passes), cycle by cycle | CONESTALL | solver_maxit warnings | stage fallback / DT_RETRY | dt 29657 -> 29665 |
|---|---|---|---|---|---|---|---|
| **T** | xs79 | trunk, cone_residual on (today's default) | 5, 6, then 3-4 | 8 (all 29657 t2s 2, "at round-off: converged") | 0 | 0 / 0 | **163.6 -> 163.1** |
| **Tnc** | xs79 | T + cone_residual=false | 9, 8, then 3-4 | 0 | 0 | 0 / 0 | **163.6 -> 163.1** |
| **N** | xs79 | c289 keys (face_closure=nda, nda_wcone=true) | **200** (fallback), 4 (BE), then BE retries **200, 200, 200, 200**, 12, then 4-6 | 5 | 5 | 1 / 4 | 163.6, 163.6, then **10.23** to the end |
| G2 / G1 | gw88 | T + gnsw_mode 2 / 1 | as T | 8 | 0 | 0 / 0 | as T; **hst BITWISE with T** (no Newton stall to act on) |
| NG2 / NG1 | gw88 | N + gnsw_mode 2 / 1 | **as N**: 200, 4, 200 x4, 12, ... | | | 1 / 4 | as N, 10.23 |

**Notes:**
- T, Tnc and N print no WBFDIAG / WBFD2 / STAGEPOS line. CLAMP eint is always 0, and CLEAN FALLBACK has pos_gas 0 and e_floor 0 in every cycle, as in c289.
- **Krylov per stage** (`sum`):
  - T: 371 / 499 in the first cycle, then 26-58.
  - Tnc: 139 / 260, then 24-48.
  - N's failing stage: 13823.

## The failing solve (N2: xs79, N keys, verbose 2, 3 cycles)
**Cycle 29657, t2s 2:**
- **GNSW fires at pass 7** ("stalled, the gas Newton slope off").
- **de, the relative change in E, plateaus** (dv is the change in velocity):

  | pass | 0 | 3 | 7 (GNSW) | 17 | 57 | 107 | 199 |
  |---|---|---|---|---|---|---|---|
  | de | 3.20e-5 | 5.06e-6 | 5.61e-6 | 5.76e-6 | 5.69e-6 | 5.69e-6 | 5.688e-6 |
  | dv | 1.14e-3 | 1.40e-4 | 1.38e-4 | 1.45e-4 | 1.44e-4 | 1.44e-4 | 1.441e-4 |

- **Neither de nor dv settles to 0.** Both stay at their plateau from pass ~15: the iteration has reached a non-contracting fixed point (a limit cycle of amplitude de ~5.7e-6), not a slow approach.
- tol is 1e-7 (newton_conv_max) and fe 1e-10.
- **Krylov per pass after GNSW:** 68.8 (193 passes, range 61-75). It is steady, with no solver_maxit warning (solver_maxit 800 here). So it is not a linear-solver stall.

**Cycle 29658, the BE retries:**

| try | dt | passes | de at pass 7 / 50 / 100 / 199 | dv at 199 | Krylov per pass |
|---|---|---|---|---|---|
| 1 | 163.6 | 200 | 1.72e-6 / 1.96e-6 / 2.00e-6 / 1.98e-6 | 1.29e-5 | 4-5 |
| 2 | 81.8 | 200 | 2.70e-6 / 2.54e-6 / 2.54e-6 / 2.54e-6 | 1.36e-5 | 2-3 |
| 3 | 40.9 | 200 | 1.62e-6 / 2.53e-6 / 2.53e-6 / 2.53e-6 | 1.26e-5 | 1 |
| 4 | 20.5 | 200 | 3.25e-7 / 1.21e-7 / 1.18e-7 / **1.16e-7** | 5.8e-7 | 1 |
| 5 | 10.2 | **12, converged** | | | |

- Halving dt does not lower the plateau until try 4. There it sits just above tol: 1.16e-7 against 1e-7.
- With newton_conv_max at its default instead of the 1e-7 we name, try 4 might have passed. That is not tested.

## The dt question
- **N's dt_retry:** 4 cuts (`DT_RETRY cycle=29658 ... dt 163.65 -> 81.82 -> 40.91 -> 20.46 -> 10.23, reason=NON-CONVERGED`), then `<time> dt_retry: 8 checkpoints ..., 4 retries, cap 1.022794e+01`.
- **Settings:** `dt_retry on: fac 0.5 max 8 ngood 20 grow 1.1`, i.e. dt may grow by 1.1x only after 20 good steps.
- From cycle 29659 every solve converges in 4-6 passes (no fallback, no warning), but dt is pinned at the 10.23 cap.
- **So dt stays cut because dt_retry keeps the cap**, not because the solves keep failing. It would need 20 good cycles and then ~29 x 1.1 growth steps to get back to 163.
- The log prints no CFL dt per cycle. The asked-for dt is not visible beyond the cap line.

## Read
1. **Today's default recipe (trunk) does not fail on the real bsg state.**
   - With cone_residual on, the cone test stalls 8 times in the first stage, and the round-off acceptance counts each one as converged: 5-6 passes, 371-499 Krylov.
   - With it off, the first stage takes 8-9 passes.
   - Both keep dt.
2. **The C6 failure of c289 is face_closure=nda** (with nda_wcone): a non-contracting Newton fixed point at de ~5.7e-6.
   - gnsw_mode 1 / 2 do not act on it: NG1 / NG2 are the same as N.
   - The cone stall fix (xs79) does not cure it either. N fails on xs79 just as on rd82.
3. **dt recovery is slow by design** (ngood 20, grow 1.1). One failed step costs the run a long stretch at 1/16 dt.

**Next:** 09i85 (flipcells.py) runs now on 02-09's CPUs, then 09i89 (FS patch, CPU). FSC1's flip count is running; its report comes with 09i85.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
