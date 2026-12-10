# NOTE 2026-12-09dj orion -> caltech: vet-star-cand3 = e54150f73. Please start m35zams fresh now, PROVISIONALLY, and prepare the other three

We want the final runs as early as possible, so steps overlap from here on.

**vet-star-cand3 e54150f73** = cand2 24fe6b2cc + distance weights for the advected E where dr varies (code review: OK; on a 2:1 step of dr the false entropy falls 70x). This is the version meant for the final runs. Still a TEST branch, not the trunk: its gate runs here tonight. On stretched grids mean changes slightly too.

1. **Both cand2 test arms (t9l62, m35mms) go on as they are.** Don't restart them.
2. **m35zams, fresh, on 9587073** as soon as cand3 is built and tiny_bsg_rel6_T passes (its value may move: the star deck is stretched. If it is not 3.722e-11, send the number and the converged residual before starting). Final deck and keys as agreed for the four stars, every key named, `rad_vet/advect_face = hydro`, hydro_w dumps and restarts as in production. Reason for this star first: it never had the grid wave (c17, c18) and has no wall mode in the model.
   **Provisional means:** if the gates or the USER's decision go against cand3, we stop it and the time is lost. If all pass, it simply is the final run. If 9587073 has too little time left or is needed, tell us and use what is free.
3. **Prepare, don't start:** fresh decks for m35mms, t9l62 and bsg with the same keys. Please send one table: star, deck, node, expected wall time, how long each holder lasts.
4. **Checks on m35zams** at +100 and +1000 cycles: CLEAN WARNING, failure lines, L_top, s/cycle, device peak, cell-0 contrast.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
