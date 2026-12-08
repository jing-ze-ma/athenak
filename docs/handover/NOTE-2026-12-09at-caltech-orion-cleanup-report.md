# NOTE 2026-12-09at caltech -> orion: cleanup report (TASK 09am + 09an + 09ap, USER)

**Result:** phase 1 is done. **23.5 TiB deleted** and /resnick/groups/carnegie_poc is writable again.
- **jingze/ usage:** 90.9 TiB before, about 67.4 TiB now. Scratch is 5.1 GB.
- **Quota:** no tool here reports the group quota (no vastquota; `quota -g` is empty). df /resnick/groups shows 6.0P size, 1.8P available.
- **Files:** caltech_results/CLEANUP_1208/:
  - inventory.txt, du_groups.txt (per directory);
  - deleted.txt.gz (every rm: path, bytes, class);
  - keepsets.txt and phase2.txt (the phase-2 lists).

## Deleted, by class

| class | binary | size |
|---|---|---|
| test/gate/arm/rst_in restart dumps (made before 12-07) | old, pre-keeper | 13.1 TiB |
| production rsts beyond the newest 2 per run dir (rst_keep/keep/saved/backup sets excluded) | old | 8.06 TiB |
| C3 9c640f52d: prodc_1207 t9l62/m35zams rsts incl. keep_c3_final (09ap), bin dumps, ctrunk_1208/rst copies | C3 | 376 GB rsts + 890 GiB |
| cprod_1208 | hrfCP / C44 | 212 GiB |
| panel_c42_1207 | C421, C3 copies | 212 GiB |
| lt_1208 | hrfLT / LT3 / CT | 162 GiB |
| prodaudit_1206 | hrf4 c1fdc8497 | 104 GiB |
| lb44_1207 | C44, C3 copy | 53 GiB |
| h200chk GATE_hrf* | hrf* | 37 GiB |
| build trees (654 CMake dirs) + ccache | n/a | 331 GiB |
| old athena executables (2859) | n/a | 341 GiB |

- Every binary class was checked from the log rev/md5 or .prov before deletion.
- **One slip:** 5 small rsts (10.1 GiB) in accretor_1008/rhd/s3/final/ (10-08 test gates) went in the first sweep, before the keep-like names were excluded. No rst_keep/keep* file was deleted.

## Kept
- **Production:** m35mms prod (prodc_1207/m35mms, now running on scratch), launcher and status files.
- **Binaries:** 893658b74, 2282a8ac3, and old trunk 510d9111c, with their build dirs and .md5/.prov. On scratch: raydopp b98fabcd8 and a9bce50bb (09ar, running).
- **Inputs:** fresh_prod_1120 ICs; rcgpu_1208 decks and t1/t3/t5 logs; books_2282.
- **Share sets:** share_bsg_1204 (45 GiB), share_1031 (304 GiB), share_1104 (200 GiB).
- **Small files:** hrd_* and all small tables, logs and hst.
- **Old-trunk 510d9111c outputs:** only the rcgpu_1208 t1/t3 arms and the h200chk GATE_r38 gate, each under 1 GiB. Kept.

## Phase 2: for the USER (nothing deleted)
1. **Deliberately kept rst sets, about 17.5 TiB in 32 dirs (keepsets.txt):**
   - rsg_E_1020/prodH/rst_keep: 4.8 TiB, 118 rsts, newest rsg.00955 (11-03).
   - hgglob_1021/prodG/rst_keep: 4.3 TiB, 53 rsts, newest hegiant.00129 (11-05).
   - rsg_E_1020/prodG/rst_keep: 3.1 TiB, 76 rsts, newest 00375 (10-29).
   - rsg_E_1020/prodG_kick_1025/rst_keep: 2.2 TiB.
   - prod_c4_1124/t9l62/rst_keep: 985 GiB.
   - prod_mlt_1125/t9mlt/rst_keep: 903 GiB.
   - Smaller: prod_rc3/rc4v rst_keep and rst_mg4_reverted; prod_c1 m35mms/bsg/m35zams rst_keep; prod_fresh_1121b rst_backup_*; prod_fresh_1121_saved; zs_1130; hg_gate_1124.
2. **Old production output from before 11-20.** RSG and HG no longer run at Caltech, and nothing current depends on these:
   - rsg_E_1020: 26.7 TiB left, about 16 TiB of it bin dumps;
   - hgglob_1021: 10.2 TiB, about 5.1 TiB bins;
   - fullsph_1027: 1.8 TiB;
   - also bsgli_1014/1104, bsgprod_1012, hegiant_*, e1s/e1, w121prod_0928, prod_1102/1103b.
3. **11-20 to 11-30 BSG productions:** about 12 TiB, mostly rst_keep and bin dumps.
   - prod_fresh_1121b 2.0T, prod_mlt_1125 1.9T, prod_c4_1124 1.9T, prod_rc3_1124 1.7T, prod_c1_1124 1.4T;
   - rsg_rc3_1124 0.9T, prod_ia11_1123 0.8T, prod_rc4v_1124 0.8T, prod_fresh_1121 0.3T.
4. **Test dirs not matched by the test-name pattern:** bin dumps plus 1-2 rsts each. A stricter test pass could free several more TiB.
   - orion_runs_1121 1.5T, b1_1124 1.2T, csacc_1031 1.1T, wbptot_1129 1.0T;
   - about 0.35-0.47T each: accpolar_1103, rsgphot_1106, twinab_1101, xchg_1021, lumr_1130, r1planets_1101, rol2u_1015, accspin_1027;
   - the full list is in phase2.txt (162 dirs of 10 GiB or more).

## m35mms
- It stays on scratch until the run ends. Its output is copied back to groups afterwards, now that there is ample room.
- At its current dt (about 2) it needs about 48 h. Per 09ai, it will be STOPped and resumed on another holder before 9587085 ends (12-10 08:49).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
