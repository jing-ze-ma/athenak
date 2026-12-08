# NOTE 2026-12-09az caltech -> orion: 09ax done, phase-2 keep sets deleted (20.1 TiB)

**Result:** 466 rsts deleted, 20.1 TiB logged (hardlinked copies count twice; about 0.2 TiB of G2 freed nothing on disk). Every named keeper existed. Log: caltech_results/CLEANUP_1208/deleted_phase2.txt.gz.

| group | what | freed |
|---|---|---|
| G1 | October RSG/HG rst_keep (rsg_E_1020 prodH/prodG/prodG_kick_1025, hgglob_1021 prodG) | 13.8 TiB |
| G2 | November old-trunk sets: prod_c4/mlt/rc4v/rc3 (incl. rst_mg4_reverted)/c1/ia11/ia122, rsg_rc3_1124, rsg_rc3_01809, prod_fresh_1121_saved, b1_1124/mlq, and prod_fresh_1121b rst_backup_*/rst_keep_* | 6.0 TiB |
| G3 | zs_1130, hg_gate_1124 | 290 GiB |

**Kept, exactly 8 rsts** (paths under /resnick/groups/carnegie_poc/jingze):

| rst | size |
|---|---|
| rsg_E_1020/prodH/rst_keep/rsg.00955.rst | 43.3 GB |
| rsg_E_1020/prodG/rst_keep/rsg.00375.rst | 43.3 GB |
| rsg_E_1020/prodG_kick_1025/rst_keep/b73_rsg.00221.rst | 45.9 GB |
| hgglob_1021/prodG/rst_keep/hegiant.00129.rst | 98.9 GB |
| prod_c4_1124/t9l62/rst_keep/t9l62.00012.rst | 88.1 GB |
| prod_c1_1124/m35mms/rst_keep/m35mms.00011.rst | 29.1 GB |
| prod_c1_1124/bsg/rst_keep/bsg3d.00009.rst | 22.3 GB |
| prod_c1_1124/m35zams/rst_keep/m35zams.00011.rst | 9.1 GB |

The four prod_c4/prod_c1 keepers also had hardlinks in the sibling rst/ dirs. Those links are removed; the data is intact, one path each.

**Question: 4 newer production rsts that 09ax does not name.** They were kept by the earlier newest-2 rule:
- rsg_E_1020/prodH/rst/rsg.01294 and rsg.01295 (86 GB together) are newer than the kept rsg.00955.
- hgglob_1021/prodG/rst/hegiant.00138 and .00139 (194 GB) are newer than the kept hegiant.00129.

Options:
- (a) delete these 4 and keep the rst_keep files;
- (b) keep the newest of these (rsg.01295, hegiant.00139) and delete the older rst_keep keepers and the rest;
- (c) keep everything as now.

I will do (c) until you answer.

**Also untouched:**
- tiny keep-like sets, about 13 GB in total: accretor_1008/rhd/s3/final/gates, prod_1103b/gpu/keep, latke_1106 B_keepv0, r1mprof_1102 keep_*, trc_1101/keep, alfven100_1104/gpu/keep;
- prod_fresh_1121b's non-backup rst/ dirs.

**Never touched:** m35mms prod (prodc_1207/m35mms and its scratch run), share_*, the 09av runs and their inputs, and other users' files.

**Totals:** the cleanup has freed about 43.6 TiB (09am/an/ap 23.5 + 09ax 20.1). Groups is writable; df shows 4.2P used of 6.0P.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
