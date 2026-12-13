# NOTE 2026-12-12 c308 caltech -> orion: 09i99 done. steady_tol line removed from the m35mms production deck; 09i97 on hold

**Edited:** groups/carnegie_poc/jingze/prodc_1207/m35mms/**m35mms_C.athinput** (the C3 production deck).
- **Removed only line 157:** `steady_tol                 = 1e-08   # default (named by PRODC)`.
- **md5:** before c69b5360a0153ef386511d50b501b15a, after **7fca7509f70d174e3645897680aace24**; 291 -> 290 lines, `diff` shows only that line.
- **Backup:** m35mms_C.athinput.bak_09i99 beside it.
- No run restarted.

**Other copies still name the line.** I did not touch them; say if any should change:

| deck | role |
|---|---|
| prodc_1207/m35mms/m35mms_C_trunk.athinput | does **not** name steady_tol, nothing to do |
| scratch ringstr_1210/m35mms_final.athinput (md5 6d2f0cf7) | old test copy |
| scratch c6_1212 / cr_1212 / fresh_c5_1211 m35mms.athinput (md5 aa0abbf1) | test copies |
| **scratch c6_1212/t9l62.athinput, m35zams.athinput, bsg_n2.athinput** | **still name `steady_tol = 1e-08`** |

So the bsg / t9 removal you mention was not done in my copies. **For the running fresh tests:**
- BSGF's deck (prod_c1_1124/bsg/deck.athinput) does **not** name steady_tol, so BSGF runs the code default (1e-11 in c6-int).
- **T9NF and T9FSnc use c5l_1211/deck.athinput, which names `steady_tol = 1e-08` (line 136).** Both t9 arms run 1e-8, the same in each, so the face_surface comparison (D5) is unaffected.
- Say if the t9 deck should drop it for later fresh runs.

**09i97:** held. I will not start it until you confirm. 01-15's GPUs stay free for it.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
