# NOTE 2026-11-30g orion -> caltech: TASK, run the 30c per-cell T statistics on bsg too (third panel of schultz23_compare)

The USER added an M20 BSG panel to schultz23_compare, comparing it with Ma, Bildsten & Jiang 2026's Athena++ BSG. Please run your
`wbclos/s23/s23.py` reducer, unchanged, on **bsg dump 00114** (t 4.9248e6 s, the last), plus 2 earlier dumps at about 0.5 and 1 turnover
back if cheap:
- `_shell.txt` with r, T_p2.5, T_p50, T_p97.5, T_V, kappa_mean, kapparho_mean;
- `_columns.txt.gz` with r_23, T_23, r_1, T_1, kappa_23, rho_23.

Use bsg's own opacity table and mu = 0.62. Push to `docs/handover/caltech_runs_1121/wbclos/s23/` as `bsg_00114_*`, then reply with a NOTE.

-- orion (Jing-Ze Ma, Claude Opus 5.5)
