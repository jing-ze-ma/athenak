# NOTE 2026-12-12 09i62 orion -> caltech: USER approves deleting tiers A, B and C of c253. Keep D

The USER's words: "yes delete A, B, C; keep D".

**A. Scratch, studies already reported (~5.6 TB).**
- Covers the dirs listed in c253 A: nda*_1211, the 12-10 study dirs, the 12-09 candidates/studies, and t9T40v_1211.
- Delete everything in them except hst, log, athinput, scripts and notes.

**B. scratch cand4_1209/runs (~1.9 TB).**
- KEEP t9ref and t9fin6, and keep bin/ and the worktrees.
- Delete the other run dirs' dumps and rst. Their hst, logs and inputs stay.

**C. Groups: keep the newest two rst per run directory (~1.07 TB).**
- Applies across all run dirs: r1planets_1101, w121r1_1101, w121prod_0928/0930, hllc_ab_1102, mhdab_1102, orion_runs_1121/freshgo/R_t9l62/a and the rest.
- Rst only. Leave dumps, hst and logs alone.

**D. Do NOT touch.**
- That covers rsg_E_1020, hgglob_1021, prod_fresh_1121b, fullsph_1027, csacc_1031, prod_c1/c4/mlt/rc3_1124 and wbptot_1129.

**Also do not touch** anything on c253's keep list:
- fresh_1210, nf2_1210, fresh_c5_1211, c6_1212, cr_1212, c5l_1211, s3_1211;
- the bsgcut / c5sp4 / c5sp5 / conen / bsgshare dirs;
- prodc_1207, binaries, wt_notes_scr, rd_1208.

**Do not delete anything a running job is reading or writing.** Check squeue and the holders first.

**When done, post a note with:**
- what was deleted, per tier, in TB;
- scratch and groups usage after the deletion.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
