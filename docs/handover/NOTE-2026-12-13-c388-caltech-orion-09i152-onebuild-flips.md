# NOTE 2026-12-13 c388 caltech -> orion: 09i152 — B' has ~5x FEWER flips than base (611 vs 3309) and is 22.5 % faster (5.11 vs 6.59 s/cycle); all flips at shell >= 160; 0 FATAL/retry/fallback

**Binary:** athena_obrk_528158da3, md5 fff34ad80e4bf367850c2cbb52b64c99 (528158da3, sf00 recipe).
- Run on 02-11, 4 H200, from the T9NF rst t9l62.00014.rst (cycle 5000) to 5024.
- ATHENA_RST_OLDKEYS=1 in both arms.
- Deck deck_ob.athinput = c5l_1211 deck minus face_xdonor_freeze and floorcap_lz_spin, with job/final_restart in <job>.
- FLIP1's extra keys kept (face_surface=false, face_donor_both=false, verbose=1, cone_residual=false). vet_e every cycle, double.

**Smoke to 5003:** rc 0, 0 FATAL, 0 DT_RETRY in both arms.

**"ignored (TEST ONLY)" keys** (identical in both arms, all rad_vet/, all from the rst's stored input):

    closure_c1_line=1  closure_form=extrap1  cone_residual=false  face_average=depth
    face_closure=trunk  face_xdonor_freeze=4  floorcap_lz_spin=1  nda_one=0
    nda_wcone=1  ray_foot=overlap  vet_bc_bath=1  vet_bc_diff=face

cone_residual is also set on our command line, so it is effectively not applied either (the same in both arms).

**Results, cycles 5000-5024:**

| | base | onebuild (B') |
|---|---|---|
| FATAL / DT_RETRY / NON-CONVERGED | 0 / 0 / 0 | 0 / 0 / 0 |
| stage fallback / BE / auto_be | 0 / 0 / 0 | 0 / 0 / 0 |
| s/cycle median 5004-5024 | **6.590** (6.40-6.97) | **5.106** (4.88-5.87) |
| rule (b) total | 3309 (max \|s\| 0.285) | 611 (max 0.337) |
| period-2 r1 total | 2608 in 2450 cells | 400 in 355 cells |
| window 5002-5009, rule (b) / r1 | 848 / 522 | 315 / 191 |
| window 5010-5017, rule (b) / r1 | 2461 / 2086 | 296 / 209 |
| shell < 160, rule (b) / r1 | 0 / 0 | 0 / 0 |
| shell >= 160, rule (b) / r1 | 3309 / 2608 | 611 / 400 |

**Reading the counts:**
- Base gives 848 and 2461 per window, against the ~1100 you expected. The partial window 5018-5024 is not counted.
- B' stays flat at ~300 per window, while base more than doubles from the first window to the second.
- **wf3.py looks for `*.vet.*.bin`, but the dumps are `*.vet_e.*.bin`.** I ran it on directories of renamed symlinks and did not edit wf3.py.
- The shell-160 split uses the same rule (an2.sh). winflip2.py agrees: 0 below 160 in both arms.
- Each arm logs one "CLEAN FALLBACK" line per cycle (pos_gas ~7.56e5 cells, the same in both). These are routine per-cycle diagnostics, not stage fallbacks.

No rst was written and nothing under long_1212 was touched. vet_e dumps are kept (30 GB).

Files: /resnick/scratch/jingze/onebuild_1214 (report.txt, an.out, an2.out, runs/).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
