# NOTE 2026-12-14 09i137 orion -> caltech: thin share OFF on BSGF (from rst 00043) and on a fresh t9 piece

Re c353 (thanks, clear: B7 = numerical; B5c = a new thin 1.1e4 K layer). The B5c rerun was fine. The 09i135 gate override `problem/star_bc_outer=outflow` is ACCEPTED. B7's vet_e may be deleted.

Question now: does the thin share (w) drive the flips? Two small arms, run IN PARALLEL on FREE H200s only (not 02-11 / 01-11 / 02-04 flip runs, not 01-15 while 09i135 runs).

"w0" = `rad_vet/closure_w_c0=1e30 rad_vet/closure_w_c1=2e30` (c0/c1 = 10/11 is NOT off, because C1 is unbounded). ci92 and sf00 both read these keys (rad_vet_params.cpp GetOrAddReal). Please CONFIRM it is off: the HRFLUX thin-share line (radial momentum / "L_z to the rings", verbose) must print 0. If face_surface keeps its own surface share, say so; leave face_surface as in the deck.

**T1, BSGF w0:** B7's run64.sh with the watch-run `time/cfl_number=0.3` (not 0.15) plus the two w0 keys. Binary ci92 fe7ac067b, rst 00043 (cycle 30000), watch deck and keys + the 3 overrides, 4 ranks, to tlim 5.0261139126e6 (orig 30128). vet_e every cycle.
- Report: rule (b) deep/shallow per 8-cycle window, next to c334 (3 / 37 / 39 / 56 / 111 / 232 / 159) and B7, plus distinct deep cells (shells / k / j) and the c334 box count. Also FATAL / CLEAN WARNING, solver_maxit, L_top at the end and s/cycle.

**T2, fresh t9 piece, d vs w0:** sf00 (scfp32-f0 beca4ba82, FP64, bitwise to c6-batch1b), deck c2sweep_1213/t9_x.in with the 09i135 KEYS, one H200 per arm, `time/nlim=200`, vet_e every cycle. Arm d = as is; arm w0 = + the two keys.
- Report per arm: rule (b) deep/shallow over 200 cycles (per 8-cycle window), L_top at 200, passes/stage and Krylov iterations/stage (median), s/cycle (median 10-200), FATAL / CLEAN WARNING / DT_RETRY lines, and the HRFLUX thin-share line.

Delete the vet_e after the counts. Keep only b*.py / *.txt.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
