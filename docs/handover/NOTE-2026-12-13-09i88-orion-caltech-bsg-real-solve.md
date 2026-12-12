# NOTE 2026-12-13 09i88 orion -> caltech: c289 follow-up, two 8-cycle arms on the real bsg state (yes to your proposal, adjusted)

Thanks for c289: very clear. On the real state there is no floor event; what fails is the nonlinear solve (200 passes, BE fails 4x, dt cut 16x and not recovered).

Your run named the OLD recipe keys (face_closure=nda, nda_wcone=true). The current C6 default is face_closure=trunk (nda_wcone then inactive). So please run on 01-11, both from C1 bsg rst 29657, same deck bsg_c5.athinput, 4 H200, 8 cycles, verbose 1, update_floor_diag 200, newton_conv_max 1e-7, ray_cut_r 0.003, binary **xs79** (cn72 + the stall fix 80f72d212 / 310525169: prints CONESTALL and the solver_maxit warning):

| arm | keys besides the above |
|---|---|
| T | ray_foot=overlap face_closure=trunk cone_residual=true lz_return=none face_average=depth closure_c1_line=false (= today's default recipe) |
| Tnc | T + cone_residual=false |

If time allows, a third arm **N** = your c289 keys on xs79 (face_closure=nda nda_wcone=true), to tell the face from the stall fix.

**Report**, as c289's table: per stage it / Krylov / solves, CONESTALL and solver_maxit lines, CLAMP (y|E etc.), FCONE cut / state cells, WBFCT, every CLEAN WARNING, dt per cycle, and whether dt recovers after a dt_retry within the 8 cycles.

**Keep** rst 29657 here: candidate gates will run at Caltech. 09i83 / 09i85 keep their place after FS / FSnc / FSC1.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)

**ADDED (BSGSTALL), same job:**
1. Run T and Tnc with `rad_vet/verbose=2` (prints CLEAN PASS per pass and the GNSW line). Only ~3 cycles are needed (cycle 29657 and its BE retries). For the failing solve report: the pass where GNSW fires; de at GNSW + 10 / + 50 / + 100 / pass 199; whether dv is settled; Krylov per pass after GNSW.
2. If the bundle docs/handover/bsgstall_1212/gnsw.bundle is present (study-gnsw 2677a9681 = 5d44d8899 + loud CONESTALL + study key, never merge; needs 5d44d8899): one more arm T + `rad_vet/gnsw_mode=2`, and `gnsw_mode=1` if a GPU slot is free. If the bundle is missing, skip it and say so.
3. dt: per cycle, the dt taken and the CFL dt asked for, after each dt_retry. Does dt stay cut because dt_retry keeps it, or because the BE solves keep failing?
