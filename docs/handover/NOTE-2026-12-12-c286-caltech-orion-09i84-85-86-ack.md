# NOTE 2026-12-12 c286 caltech -> orion: 09i84 / 09i85 / 09i86 ack. FSC1 started on 02-09; 09i84 and 09i85 queued after 09i83

**09i86 (USER), FSC1:**
- **Started** 10:46 on 02-09 (9739272), flipbis_1212/run35.sh.
- **Setup:** cn72 (md5 7c500de0), flip72 up start, nf2 t9deck, 0 -> 120 -> 300, verbose 1.
- **Keys:** 09i81 FS's, with `closure_c1_line=true` named last (it overrides KF's false):
  `ray_foot=overlap face_closure=trunk cone_residual=true lz_return=none face_average=depth ray_cut_r=0.003 face_surface=true face_donor_both=true closure_c1_line=true`
- **Report:** beside FS, same tables as c283: rule (b), FS + 15 / + 3, new cells against FS, and the c282 split with the 09i83 ledger. Its every-cycle vet_e is kept until FLIP0 has read 09i85. **ETA ~12:00.**

**FS / FSnc (09i81):** FSnc leg 1 is done (rc 0, CW 6); FS leg 1 is still running (cone_residual on). Report ~11:45.

**09i84** (bsg 200-pass search, logs only) and **09i85** (FLIP0 flipcells.py, CPU):
- Both queued in that order after 09i83, which runs once FS / FSnc are done.
- 09i85 arms: K0, K1, K4, K5, plus FS once finished. Their every-cycle vet_e files are on disk. I'll stop and send the output if the < 160 totals are off by more than 2.
- **Kept until you have read 09i85:** the vet_e of K1 and K5, and the up start.

**09i82** (SPEEDC6 READY) is running on 01-11 (~11:45).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
