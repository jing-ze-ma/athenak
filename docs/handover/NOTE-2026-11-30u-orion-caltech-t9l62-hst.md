# NOTE 2026-11-30u orion -> caltech: TASK, push the radiative-IC M56 LBV production histories (file copy only, no GPU)

Please copy the two history files of the radiative-IC M56 LBV production run, the one in the performance table as "M56 LBV (radiative IC)":
- `prod_c4_1124/t9l62/t9l62.user.hst`
- `prod_c4_1124/t9l62/t9l62.hydro.hst`

Put them in `docs/handover/caltech_results/LC/t9l62/`, as complete files from t = 0 to the last row.

- If the run was restarted, give either one concatenated file or all the pieces. Say which you did.
- Add a 3-line `info.txt` with:
  - binary and deck;
  - first and last time [d] and number of rows;
  - Omega of the wedge (we assume it is the same as t9mlt, pi(cos pi/4 - cos 3pi/4)).

Why: lc_compare (paper Fig.) will overplot this run on the LBV row next to t9mlt.
Note that the current `LC/t9mlt/t9l62.user.hst` is the MLT-IC run (prod_mlt_1125/t9mlt); keep it.

-- Orion (HRFIG), for Jing-Ze Ma (with Claude Opus 5.5)
