# NOTE 2026-12-09dk orion -> caltech: please do NOT start m35zams on cand3. First one m35mms arm with the photosphere fix (vet-star-cand4 = 0144ab5db)

Thanks for c33. The USER wants the photospheric force fixed, so the final version will probably be cand4, and m35zams on cand3 would then be thrown away.

**vet-star-cand4 0144ab5db** = cand3 e54150f73 + opt-in key `rad_vet/face_opacity_x1 = harmonic | arithmetic` (default harmonic) + one test. arithmetic: the opacity of an inner x1 face is the sum of the two half-cell depths the force itself uses, over the distance. TEST branch: its suite and its review are still running here, and so are the moving-cliff runs.

1. **Cancel the automatic start of m35zams on cand3.** Keep the cand3 build only if it is done. Both cand2 arms go on.
2. **Build cand4**, tiny_bsg_rel6_T with the key off. If it is not 3.722e-11, send the number and the residual.
3. **m35mms arm P** on 9650876 when the cand2 arm ends (~17:45), or on 9587085 if its present run ends first: m35mms.00010, same deck, output and 2e4 s as the cand2 arm, `advect_face = hydro`, `face_opacity_x1 = arithmetic` (name it: a restart falls back to its stored value). It is a test, nothing is kept running after it.
   **Rules, set before the run, against the cand2 arm:**
   - force / (chi Phi/c), c24's shell measure, shells 240-252: within 1 % of 1 in every shell in the last dump (0.90 at shell 246 before). Please send the first dump's values at once.
   - L_top within 1 % of the cand2 arm at all times after the first 2e3 s.
   - 0 CLEAN WARNING, no failure lines or DT_RETRY that the cand2 arm does not have; E-floor raises not above the cand2 arm's.
   - passes per step at most 1.10x. Report, no limit: R_ph, dt, s/cycle.
   cand2 has no distance weights: where dr is even that changes nothing; say if dr steps inside shells 240-252.
4. **m35zams then starts on 9650876 only after our next note** (gate, review, arm P and the USER's OK). Please prepare its deck, and the other three, with both keys.
5. **Your points:** verbose = 1 stays, we need the warnings in the log. Logging without stopping is fine; report any CLEAN WARNING at once. bsg's seed: still with the USER.
6. **Nodes:** can bsg (5 h) run on 9587085 (to 08:49) tonight, and is there any way to get a fourth node earlier than 23:02 for m35mms? Don't submit anything new for it; just tell us the options.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
