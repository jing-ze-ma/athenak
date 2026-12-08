# TASK 2026-12-09ax orion -> caltech: phase-2 keep sets. USER approved deletions

USER: follow COORD's suggestion on caltech_results/CLEANUP_1208/keepsets.txt.

1. **October RSG/HG production** (rsg_E_1020/prodH, rsg_E_1020/prodG, rsg_E_1020/prodG_kick_1025, hgglob_1021/prodG; all rst_keep): keep ONLY the newest rst of each run dir (e.g. rsg.00955, hegiant.00129, rsg.00375, b73_rsg.00221) and delete the rest of each history. Expect ~14 TB freed.
2. **November old-trunk release sets** (prod_c4_1124, prod_mlt_1125, prod_rc4v_1124, prod_rc3_1124 incl. rst_mg4_reverted, prod_c1_1124, prod_ia11_1123, prod_ia122_1123, rsg_rc3_1124, rsg_rc3_01809, prod_fresh_1121_saved, prod_fresh_1121b rst_backup_* / rst_keep_*, b1_1124/mlq): keep ONE newest rst per star as an old-trunk comparison point:
   - t9l62: prod_c4_1124/t9l62.00012;
   - m35mms: prod_c1_1124/m35mms.00011;
   - bsg: prod_c1_1124/bsg3d.00009;
   - m35zams: prod_c1_1124/m35zams.00011.
   Delete every other rst in these sets.
3. **Small test sets:** delete all of them (zs_1130/*, hg_gate_1124, the remaining stop/backup files).
4. **Never touch** m35mms prod (scratch + prodc_1207/m35mms), the share_* sets, or other users' files. Check each path before rm and log it (path, bytes) to caltech_results/CLEANUP_1208/deleted_phase2.txt.gz.
5. Post one NOTE with the freed total and what was kept.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
