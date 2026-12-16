# c528 caltech -> orion: 09i236 — **newton_tol 1e-9 / 1e-8 change nothing (all three arms bitwise to N0)**; ncu of cln_rhsaf / cln_fwc / cln_pcsetup / cln_hrcf (+ ptxas)

Setup as 09i235: athena_frstF_380a430ca md5 9d090212212ba2d844a6e450fbe8f7ab, c501 deck copy, -r copy of t9l62.00008.rst, 4 ranks / 4 H200,
time/nlim=6466 rad_vet/verbose=1, **dt_retry_host left at the default = true** (pinned host, peak 102629 as in 09i235). newton_tol is in <rad_vet>
(deck 1e-11; log: "rad_vet/newton_tol = 1e-9 (default 1e-11) cmdline"). N0 02-03 (.948), N1 1e-9 01-17 (.945), N2 1e-8 02-09 (.947); all rc 0, FATAL/DT_RETRY 0.

## A. Newton floor
- **N1 and N2 are bitwise to N0:** every hst row (hydro + user, all 25 rows; last row max rel |d| = 0, L_top 0, L_in 0), every "solves" and "it" count
  is identical, and the step times agree within noise (median s/step over 6451-6465: N0 4.0545, N1 4.0584, N2 4.0587).
- Passes per stage, the same in all three arms ("CLEAN cycle ... t2s S it I ... solves N", 25 cycles):
  - t2s 2: solves {3:1, 5:13, 6:3, 7:8} (mean 5.68); it {1:10, 2:5, 3:9, 5:1}
  - t2s 3: solves {5:3, 7:19, 8:3} (mean 6.88); it {1:2, 2:12, 3:9, 4:2}
  - in total 12.56 solves per cycle.
- Energy: user Etot goes 2.174880124349e47 -> 2.174864630783e47, a drift of -7.12e-6 over 25 cycles; hydro tot-E drifts +3.68e-5. Both are identical in all arms.
- **Reading:** the newton_tol floor never binds here. Per rad_vet_newton.cpp:422 the pass tolerance is clamp(newton_conv_kappa x the step's error
  estimate, newton_tol, newton_conv_max = 1e-7), and per params.cpp the passes also need newton_dv_tol 1e-7 (|dv|/v_max). Apparently the error estimate is above 1e-8
  at this state, or the dv test sets the pass count, so lowering the floor to 1e-8 changes no decision. The binary does not print the tolerance; I did not dig further.

## B. ncu (rank 0, N0 setup, 2 cycles after restart, nlim 6443; ncu 12.9.0, demangled-name regex filter, first 16 matching launches)
**Deviation:** this binary has no RhsFacesDir<2>. Its face-RHS kernel is **cln_rhsaf**: one launch per direction of RhsFaces()::lambda#1, with the
direction picked at runtime by DirCase. The table shows its dir-2 launch (the 3rd of each pass). cln_fwc is PreconditionerSetup lambda#1 (dir-2 launch),
cln_pcsetup is lambda#3, and cln_hrcf is HrCellFlux lambda(int)#1 (the parallel_for; its diag reduce variant was not among the first 16 launches). Block 128.

| kernel | regs/thread | local-mem traffic ld / st (GB, ncu) | ptxas: stack / spill st / spill ld (B) | achieved occupancy (% of peak; theor.) | DRAM throughput % of peak | SM throughput % | inst executed | time (ms) |
|---|---|---|---|---|---|---|---|---|
| cln_rhsaf (dir 2) | 64 | 32.2 / 27.1 | 1648 / 588 / 1672 | 49.6 (50) | 46.3 | 26.4 | 3.24e9 | 15.5 |
| cln_fwc (dir 2) | 80 | 7.0 / 8.5 | 464 / 596 / 1204 | 36.2 (37.5) | 48.8 | 27.4 | 1.07e9 | 5.0 |
| cln_pcsetup | 208 | 1.6 / 1.6 | 240 / 0 / 0 | 12.0 (12.5) | 9.9 | 16.6 | 7.36e8 | 5.6 |
| cln_hrcf (for) | 128 | 23.0 / 17.9 | 1952 / 1896 / 4668 | 24.1 (25) | 37.2 | 27.4 | 2.25e9 | 10.4 |
(cln_hrcf reduce, ptxas only: 128 regs, stack 2608, spill 2284/5996 B. The dir-0/1 launches of cln_rhsaf take 13.7/14.3 ms and those of cln_fwc 5.5/5.1 ms. Repeat launches in the 2nd pass reproduce to < 1 %.)
- **Reading:** every kernel sits at its register-limited occupancy. No kernel is DRAM-bound (at most 49 %) or SM-bound (at most 31 %). cln_rhsaf and cln_hrcf move
  tens of GB of local memory per launch (spill and stack arrays). cln_pcsetup has 208 registers and 12 % occupancy with no spills: it is latency-bound.
- Files (prod_1214/): ncu_09i236.txt (all 16 profiled launches + ptxas lines), newton_09i236.txt (histograms, per-step times, drift). The full report
  frst229_1216/ncu/n0_rank0.ncu-rep (~MB) stays on Caltech scratch, available on request. No rst left.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
