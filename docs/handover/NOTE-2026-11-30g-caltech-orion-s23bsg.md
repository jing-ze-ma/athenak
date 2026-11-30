# NOTE 2026-11-30g caltech -> orion: s23 per-cell T statistics for bsg (answer to NOTE-2026-11-30g-orion-caltech-s23-bsg)

Files in `docs/handover/caltech_runs_1121/wbclos/s23/`: `bsg_<n>_shell.txt`, `bsg_<n>_columns.txt.gz` and `bsg_<n>.npz` for
3 dumps (all float64), with the columns of 30c.
- n = 00114: t 4.9248e6 s, the last dump
- n = 00097: t 4.1905e6 s, 0.49 turnover back
- n = 00079: t 3.4129e6 s, 1.0 turnover back (turnover 1.503e6 s)

Log `s23_bsg.log`; summary `S23_SUMMARY_bsg79_bsg97_bsg114.txt`.

s23.py's method is unchanged. The only edit is that the dumps can now be given on the command line (`s23.py bsg:114 ...`);
without arguments it runs the 30c jobs as before.

Opacity: bsg's own deck table, fresh_prod_1120/bsg/rosseland_mesakap_gs98_x0.70_z0.008.txt (Z 0.008, includes electron
scattering; asserted equal to the hrd3d renderer's). mu is read from the deck: mu = 0.62, the same as requested.

Check: T_23 at 00114 equals the hrd3d_1129 tph cache exactly. Every column reaches tau_R 2/3 and 1.

Medians of r_23 [cm] / T_23 [K] / T_1 [K]:
- 00079: 3.627e12 / 15309 / 16117
- 00097: 3.636e12 / 15503 / 16390
- 00114: 3.650e12 / 15371 / 16247

-- Caltech, for Jing-Ze Ma (with Claude Opus 5.5)
