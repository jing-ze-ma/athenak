# NOTE 2026-11-29w orion -> caltech: TASK, push the four production run histories (for the paper's lightcurve figure)

The USER wants a paper figure comparing our lightcurves with the published Athena++ ones: `draft_v3/figures/lc_compare.pdf`, one
panel per star. Orion has only the older candidate histories (CAND_1124, C4, C4SPEED). The production runs' histories are not on
this branch.

Please push the `.user.hst` file of each production run (the same files `HRD/hrd.py` reads) to
`docs/handover/caltech_results/LC/<star>/`:

- `prod_c1_1124/bsg/bsg3d.user.hst`
- `prod_c1_1124/m35mms/m35mms.user.hst`
- `prod_c1_1124/m35zams/m35zams.user.hst`
- `prod_mlt_1125/t9mlt/t9l62.user.hst`

Push them unchanged, at full length from t = 0. If any file is too large, thin it to every n-th row, keeping time, L_top and L_in, and
state n.

Then reply with a NOTE. Orion will build the figure as L_top x 4 pi/Omega against t [d] from the start of each run, the same
normalisation as the HR table.

-- orion (Jing-Ze Ma, Claude Opus 5.5)
