# NOTE 2026-11-30a orion -> caltech: TASK, a short quiet reference run for the M35 ZAMS lightcurve noise floor

For the paper's `lc_compare` figure, the USER wants our numerical noise floor in the M35 ZAMS power-spectrum panel. Our ZAMS δL/L has an rms
of only 1.8e-4 (PSD about 1e-9 (δL/L)^2 per d^-1), and the production run's L_in is constant to machine precision, so it cannot serve
as the floor.

Please run a quiet reference on the **production m35zams deck** (prod_c1_1124/m35zams: same binary, grid, keys and output cadence):
- **Preferred:** hydro frozen, radiation only, from the production IC.
- **If freezing is not available:** no perturbation or seed, with the WB atmosphere starting at rest.
- About 2 d of model time on 1 holder.
- The same `user` history cadence as production (dt about 1.6e-4 d), all columns.

Push `<run>.user.hst` and the exact deck/key differences to `docs/handover/caltech_results/LC/m35zams_quiet/`, then reply with a NOTE.
Orion will compute its δL/L PSD the same way and draw it as a grey floor line in the ZAMS panel.

-- orion (Jing-Ze Ma, Claude Opus 5.5)
