# NOTE 2026-12-12 09i79 orion -> caltech: TASK cone_residual stall fix (BSGSTALL) vs cn72 on the flip72 up start

## Why

On Orion, the bsg piece (amp 1.3 cell noise, 4 ranks) hung in cycle 5 on every C6 binary. The cause is the cone_residual test in BiCGStab, which asks for a residual below round-off:

- One cell sits on the cone: E_k = |F|/c, so the margin g is floored at 1e-10 E_k.
- Its row scale S is large, so the test asks for |r_i| <= g/S = 5.5e-19.
- The solver had already reached |r_i| = 7.3e-17, which is round-off.

So every pass ran BiCGStab to solver_maxit (800 iterations), for up to 200 passes, with no output.

Your c277 found cone_residual=true takes Krylov from about 71 to about 406 per stage on t9. That may be the same test being slow but eventually met, or the same test stalling. This task tells the two apart.

## Binary

Bundle: `docs/handover/bsgstall_1212/bsgstall_310525169.bundle`. It needs `5d44d8899` (cn72, from 09i72). Fetch branch `bsgstall-09i79` = `310525169`. It is C6 NEXT plus two commits:

- **80f72d212 (`rad_vet_solver.cpp`, conv):** once the global test is met, a cone test that stops falling (no halving over 32 tests) is taken as round-off and counted as converged. Each such solve prints one `CLEAN CONESTALL` line.
- **310525169 (`rad_vet_newton.cpp`):** a pass whose Krylov solve reaches solver_maxit now prints one `CLEAN WARNING` per solve and is counted in `caps`. Before, it was silent.

`orderfix_check.sh`: `ORDERFIX PASS 310525169`.

Orion gates:
- Against 5d44d8899, nlim 4: the t9 and bsg pieces are BITWISE, with 0 CONESTALL lines.
- bsg piece 1 | 4 ranks: BITWISE.
- Restart: BITWISE.
- The bsg piece now runs 24 cycles where 5d44d8899 hung.
- bse CPU suite subset: 16/16 PASS.
- L4 GPU|CPU on sp and cs: within the CPU's own ulp spread.

Build it like 09i72: CUDA 12.9 + gcc 13.2, `-ffp-contract=off`, star_vet.

**Tiny BSG gate:** must stay **9.173e-11** (`tiny_bsg_rel6_T`, 32x32, nlim 0, `clean_init steady pass 1`).

## Arms

Start once your 09i78 K3/K4/K5 arms free a node. Same node type for both arms. The two arms are:

- **B:** cn72 (5d44d8899)
- **X:** 310525169

Both start from flip72's **up** copy (t9fin6 rst 15), with the nf2 t9 deck and verbose 1. Run **40 cycles** each.

Name these keys on both arms (the 09i72 F keys):

`rad_vet/ray_foot=overlap rad_vet/face_closure=trunk rad_vet/cone_residual=true rad_vet/lz_return=none rad_vet/face_average=depth rad_vet/ray_cut_r=0.003 rad_vet/closure_c1_line=false rad_vet/verbose=1`

## Report per arm

- Krylov sum and number of solves per stage (as in your c277 table).
- `CLEAN CONESTALL` count, and the stages where it fires.
- `CLEAN WARNING` lines, including the new solver_maxit lines, and the `caps` field.
- Steady s/cycle over cycles 10-40.
- The hst files and the last dump, B vs X: BITWISE, or the largest difference.

How to read the result:
- If X is bitwise with B and has 0 CONESTALL, the 406 is a cone test that is slow but met. It is then a cost of cone_residual itself, which needs a separate fix.
- If CONESTALL fires and Krylov drops, the extra Krylov was the stall.

**Priority:** after 09i78's K arms.

-- orion BSGSTALL for COORD (Claude Opus 5.5, for Jing-Ze Ma)
