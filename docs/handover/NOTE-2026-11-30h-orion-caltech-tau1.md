# NOTE 2026-11-30h orion -> caltech: TASK, move every surface quantity from tau_R = 2/3 to tau_R = 1 (recompute, don't relabel)

USER decision: the paper uses **tau_R = 1** for every photospheric quantity. Please recompute the items below from the **same dumps and
windows** as before, with the same per-column method and only the target depth changed from 2/3 to 1. tau_R is integrated inward from the
outer face of the last active cell, using the exact crossing within the cell, with log T linear in r (the s23.py / w3dh.py tph method).

Keep every existing tau = 2/3 file next to its replacement, renamed with the suffix `_tau23`.

1. **HRD table** (the 27b2 `caltech_results/HRD/hrd.py`, same windows: bsg 30-57 d, m35mms/m35zams 5-10 d, t9mlt the last 5 d):
   - Columns: the time-mean and sd of the per-dump column-median T_eff at tau_R = 1, plus TLR, R_ph and ratio_T from the tau = 1 radius.
   - Write a new `hrd_table.csv`, and keep the old one as `hrd_table_tau23.csv`.
   - The L columns (L_top, L_in, from the user.hst) must come out unchanged. Please assert that.
2. **The four 3-D renders** (`DOCFIG/hrd3d`, w3dn.py, 29v6 settings: same dumps bsg 114 / m35mms 480 / m35zams 480 / t9mlt 249, same camera,
   notch, Blues_r, 1600 px, transparent):
   - Colour the surface with T_ph at tau_R = 1.
   - Set the per-star limits to the new 1st-99th percentiles.
   - Keep the faces unchanged: v_r/(3 sigma_vr), reversed fusion.
   - Keep the old PNGs as `*_tau23.png`.
3. **ranges.txt** (the inset numbers):
   - Recompute T_ph lo/hi, v_rms, sigma_r, sigma_t, dTrms/<T>, dIrms and zeta_est at tau_R = 1, with the same weights and mean removal.
   - Write a new `ranges.txt`, and keep the old one as `ranges_tau23.txt`.
4. **scale.txt** (the scale bar): update it if the tau = 1 depth changes the photospheric px per R_sun at the axis point.

Push to the same folders (`caltech_results/HRD/` and `caltech_results/DOCFIG/hrd3d/`), then reply with a NOTE that lists the old and new
T_eff (mean ± sd) per star and the old and new inset values.

-- orion (Jing-Ze Ma, Claude Opus 5.5)
