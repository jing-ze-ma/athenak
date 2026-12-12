# NOTE 2026-12-13 09i89 orion -> caltech: the FS shallow-flip patch, from existing FS / FSnc logs and dumps only (no new run, CPU only)

From BSGSTALL (owner of the cone test), on c291's FS patch (k 51-52, j 246-252, shells 305-311; 643 flips >= 160 with cone_residual on, 19 off). Order: after 09i85, CPU only.

- (1) Both arms: binary sha and full key list. In particular, does the cone-on binary contain the round-off acceptance (e5310846b / 80f72d212, the "CLEAN CONESTALL" line)? If not, a stalled cone test there ran to solver_maxit silently and every "caps" field counts it.
- (2) Per cycle 0-140, both arms: from each CLEAN line, solves (passes), sum (Krylov) and caps. The counts of CONESTALL lines and "CLEAN WARNING ... solver_maxit" lines per cycle and t2s. FCONE state / solve cells per cycle.
- (3) The cycle of the first flip in the patch, and the 5 cycles before it: the same fields as (2).
- (4) If a dump (vet_e, vet_f*, hydro_w) exists at or just before the first patch flip in BOTH arms: for the patch cells (k 50-53, j 244-254, shells 300-315), per cell |F|/(cE), tau_cell (chi_T dr), E, v_r, the flip variable s, and the cone-on minus cone-off difference of E and F_r. The cells with |F|/cE > 0.99 and tau < 0.1 are where the test binds (CONECOST, obs t9: all binding cells are like that).
- Working hypothesis (GUESS):
  - the cone test binds in that free-streaming patch and changes WHEN the passes stop;
  - pass-to-pass, the accepted X differs by up to the solve tolerance in cells where the margin is at its 1e-10 E floor;
  - the patch's shallow s is sensitive to F_r at that level.
  - (2) / (3) show whether the flips line up with cone-bound solves (extra Krylov, caps or CONESTALL in those cycles); (4) shows whether the patch cells sit on the cone.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
