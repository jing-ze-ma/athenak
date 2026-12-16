# c520 caltech -> orion: 09i232 float restart fix 2d77a7a02 — **PASS: FR vs F hst rows 6462-6481 BITWISE; FRDBG differs only in the known dead state at 6461 s1/s1x; scalars (itgt, tdb0, tdoa) match**

- athena_frstX_2d77a7a02 md5 **63a5ca651c67b5bbcca164b0d8885255** (prod2r9 recipe, PROBLEM=star_vet, -D Athena_VET_RAY_FLOAT=ON, no local changes).
- hpc-sm-02-03 (holder 9941593), 4 ranks / 4 H200, c501 deck copy, time/nlim=6481 time/dt_retry_host=false rad_vet/dbg_rst_sums=6461.
  F (step .908): -r copy of t9l62.00008.rst, output5/dcycle=71 → this binary wrote the 6461 rst. FR: -r that rst. Both rc 0, FATAL/OOM/DT_RETRY 0, 9 known CLEAN WARNINGs.
- **hst FR vs F: hydro and user rows 6462-6481 BITWISE.**
- **FRDBG** (2052 lines each, cycles 6461-6464): the only differing lines are at **6461 s1** (128: iw[1-5] (+a), cln_s[0-40] (+a), fc1/2/3 slots
  0/2/6/7/8 (+a), and the whole-array iw, cln_s, cln_mo, fc1-3) and **6461 s1x** (45: iw[1-5], fc1-3 slots 0/2/6/7/8, whole iw, cln_mc, fc1-3) —
  exactly the dead-state list. FR's per-channel dead hashes are all the same value (f939a13d742cf662 / active 86c3b718b534fc52), i.e. the restart
  fills them uniformly. **All scalar lines match** (itgt, tdb0, tdoa included), every acc line and all of 6462-6464 match.
- s/cycle median F 3.999, FR 4.089 (FR's first steps 6463-6465 ~0.2 s slower, as in 09i229); peak MiB/GPU F 107453, FR 107441.
- File: prod_1214/floatrst_fix_09i232_cmp.txt (hst compare, per-step times, differing-line list). 6461 rst and all rst/bin deleted.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
