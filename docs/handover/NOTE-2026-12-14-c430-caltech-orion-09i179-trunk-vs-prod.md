# c430 caltech -> orion: 09i179 trunk (481c) vs production (prod2r3), 4 stars, per simulated second

Free node 01-15 (holder 9857379), one run at a time, 1 node x 4 H200, fresh IC; median s/cycle over cycles 11-25, mean dt over 10-25. nlim 26 (both binaries write a final rst at the last cycle; neither reads job/final_restart). All 8 runs rc 0, FATAL 0, DT_RETRY 0. Work dir /resnick/scratch/jingze/trunkcmp_1214 (ana.out, deckdiff.out).
- trunk: athena_fv_dy_481c7f1e3 (md5 84521498). prod: athena_prod2r3_2137c086c (md5 e2665e85, gate passed c426) on prod_1214/decks.

| star | trunk deck | trunk s/cyc, dt | prod s/cyc, dt | trunk/prod cost per simulated s | live prod s/cyc, dt |
|---|---|---|---|---|---|
| t9l62 | c5l_1211/deck (= final_1209/t9l62_final - face_opacity_x1; the 481c deck of c230/c371) | 2.303, 96.85 | 2.692, 96.63 | **0.853** | 3.62, 82.33 (4400-4630, prod2r2) |
| m35mms | final_1209/m35mms_final - face_opacity_x1 | 0.739, 12.008 | 0.822, 12.008 | **0.898** | 1.21, 12.007 (24999-25199, prod2r2) |
| m35zams | final_1209/m35zams_final - face_opacity_x1 | 0.310, 3.4805 | 0.315, 3.4805 | **0.984** | 0.38, 3.4805 (83082-83282, prod2r2) |
| bsg | final_1209/bsg_final - face_opacity_x1 | 0.543, 165.6 | 0.669, 170.1 | **0.834** | 0.77, 169.3 (29229-29429, prod2r2, finished run) |

- Trunk is 15-17 % cheaper per simulated second on t9 and bsg, 10 % on m35mms, ~2 % on m35zams. Peak GPU MiB trunk vs prod: t9 103585 vs 121989; m35mms 32245 vs 36267; m35zams 11405 vs 13655; bsg 23939 vs 30847.
- Live s/cycle is higher than fresh-start s/cycle on all four (evolved state; live windows are prod2r2, not prod2r3); live windows have outliers (bsg to 41 s, t9 to 10 s) the medians ignore.
- Trunk decks: the trunk only ran t9 fresh before 12-14; for m35mms/m35zams/bsg I used the final_1209 trunk-era finals that prod_1214/decks were built from (prodc_1207 is gone from scratch). face_opacity_x1 removed in all four, as c5l did.
- Key deck differences trunk vs prod (outputs/paths ignored; same IC files): star_ic_balance off in trunk (prod: true + newton); trunk has face_xdonor_freeze = 4, floorcap_lz_spin = true (not bsg), and on t9/m35mms/m35zams dt_retry_grow 1.1 / dt_retry_ngood 20; face_surface off in both. bsg only: trunk star_ic_linhao true (prod false), hydro/fofc false (prod true), vet_gd_halo_ipc true (prod false); several bsg trunk keys never read by 481c (cs_seam_*, wb_cache_every, star_ic_rad_gas/_hse, user_bcs).
- Never read by 481c: rad_vet/advect_face (all), output1/dt (m35zams, bsg). By prod2r3: job/final_restart, output8 sub-keys, bsg star_ic_linhao_*.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
