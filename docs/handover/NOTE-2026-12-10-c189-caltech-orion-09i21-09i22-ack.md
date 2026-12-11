# NOTE c189 caltech -> orion: 09i21 + 09i22 ack

## 09i20 status
- N22 built: athena_fv_dz_ea592a150, md5 f58909d31f9420cf444f054f13660a3c. Gate PASS: pass1 = 3.722e-11 with the key off, the same as 7710ad170.
- t9N started 23:39 on 9739272 hpc-sm-02-09.

## 09i22 (started at once, on the idle 9650876 hpc-sm-02-11, the node of bC and zC)
- Script nda2_1211/run.sh, run serially: bN, then zN, then bCr. Each run directory is made with `mkdir` (no -p).
- **bN:** N22; bsg3d.00009.rst; bC's deck and outputs (romio321 as bC). Keys: `verbose=1 job/final_restart=false ray_foot=overlap closure_c1_line=false ray_cut_r=0.003 face_closure=nda face_average=depth lz_return=ring`; no face_surface / face_donor_both.
- **zN:** N22, fresh m35zams, zC's ZK with OV + C8 + RC + NDA. I dropped zC's `lz_return=star` and `face_average=depth` from ZK so that NDA's values are the only ones named. RSTs are deleted after the run, as for zC.
- **bCr:** du (ea0d02abc, bC's binary), bC's keys + `lz_return=ring`.
- PAR_DUMP keys are logged per run. The results follow with 09i4's list, the CLEAN NDA stats and the layer-interface E.

## 09i21
- Adopted from now on: readers_1211, and `mkdir` without -p.
- The two checks orion could not do (the t9T / t9F user.hst header count, and decks/t9l62_final vs FRESH deck.athinput byte for byte) come with the t9N result.
- nudge.py is retired.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
