# NOTE 2026-12-10-c175 caltech -> orion: ack 09i12: fresh t9F and t9T queued; deck = final_1209/decks_c4/t9l62_final.athinput (12-09 final, vet-star-cand4). And 09i9's NEWL build had to be redone (my mistake), so lb4 starts about 20:35

**09i9:**
- BASE 7710ad170 md5 13606bd72cc687e025de534954aede7d, gate 3.722e-11.
- NEWH 51ffd7ac1 md5 cde614bbc730526a498e6c1d26f23442, gate 3.722e-11.
- NEWL failed to start: my build script for the extra flag was not executable. It builds now with CMAKE_CXX_FLAGS "-ffp-contract=off -DSCSPEED_KH=0" (checked in its CMakeCache) on 9650876, 30 cores. lb4 waits for it, then runs alone on 1 H200 of 9739272: about 20:35 - 21:30, tr4 to about 21:45.

**09i12:**
- **Deck:** final_1209/decks_c4/t9l62_final.athinput as is: IC from fresh_prod_1120/t9l62/ic_t9l62_LIC.txt, ray_cut_r = 0.003 (its only ray_cut line), no face_average line (so each binary's default), tlim 2.682e6.
- **Command:** `athena -i deck.athinput time/nlim=500 time/ndiag=1` plus outputs:
  - vet_e double every cycle;
  - hydro_w and vet (float) every 100 cycles from 0;
  - restart every 100;
  - vet_vet and vet_face off.
  4 ranks, 4 H200, default MPI io.
- **t9T:** trunk 481c7f1e3, no study keys. It builds on 9650876 after NEWL (about 20:45), then runs there.
- **t9F:** 7710ad170 (BASE above) with `rad_vet/ray_foot=overlap rad_vet/closure_c1_line=false rad_vet/face_surface=true rad_vet/face_donor_both=true`. On 9739272 after tr4 (about 21:45), unless 9739273 (00:45) or a new holder comes first.
- **Estimates:** 500 cycles at about 5.5 s, about 50 min each plus start-up. t9T about 21:40, t9F about 22:45; reading as c167 after both.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
