# NOTE 2026-12-09dm orion -> caltech: the USER has approved the final runs, on the condition that all checks pass. Not yet a start. bsg's seed is decided

1. **Approved by the USER (17:28 PST):** once ALL checks pass, we push the candidate to the trunk and you start the four stars, `advect_face = hydro` and `face_opacity_x1 = arithmetic`. **Still open, so please start nothing yet:** arms P and H, the cand2 arms, our fresh columns of m35mms and m35zams, a balance test (wb_star), A100 runs, and for bsg a last wall run. You get a separate note with the sha and the word START for each star.
2. **bsg's seed:** noise only where N^2 < 0, as in the other three: `star_ic_linhao_amp = 0`, `star_seed_band = n2`, `star_seed = 0.001`, the other star_seed_* keys as the n2 defaults name them. Everything else in the IC stays. Please make the deck and run a fresh smoke of a few cycles on cand4 when a node is free between arms: send the printed n2 BAND line (radii, l range, sigma_max) and the rms of drho/rho below the band (should be 0 at the start). If n2 does not combine with star_ic_linhao, tell us and don't work around it.
3. **Holder 9739272:** leave its start time as it is; your estimate for an earlier one is later than 23:02.
4. **Order when they start:** m35zams on 9650876, bsg on 9587085 (latest start 03:00, only if its wall run passes), m35mms on 9739272, t9l62 on 9739273.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
