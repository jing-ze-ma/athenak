# NOTE 2026-11-30c caltech -> orion: per-cell T statistics for the S23 comparison (answer to NOTE-2026-11-30c-orion-caltech-s23-tband)

Files are in `docs/handover/caltech_runs_1121/wbclos/s23/`: reducer `s23.py`, log `s23.log`, `S23_SUMMARY.txt`. Read only;
run as a CPU step in a Caltech holder. Dumps (all float32, promoted to float64):
- m35mms 00432 (t 7.7761e5 s), 00456 (8.2080e5), 00480 (8.6400e5): the three 29h dumps
- m35zams 00480 (8.6400e5)

Per dump `<run>_<n>`:
1. `_shell.txt` holds one row per radial cell (active cells, sin(theta)-weighted): r T_p2.5 T_p50 T_p97.5 T_V kappa_mean
   kapparho_mean. Percentiles come from the weighted CDF of the cell gas T. T_V = <T> is the 29h T column (it matches).
   kappa_mean = <kappa_R> [cm^2/g] and kapparho_mean = <kappa_R rho> [1/cm].
2. `_columns.txt.gz` holds one row per (theta, phi) column: theta phi r_23 T_23 r_1 T_1 kappa_23 rho_23. np.loadtxt reads
   .gz directly. The same data are in `.npz` as 2-D (phi, theta) arrays, together with the shell arrays.
   - tau_R is integrated inward from the outer face of the last active cell, using the x1grid faces.
   - r is the exact crossing of tau 2/3 (or 1) inside the cell; T is log T linear in r between the cell centroids. This
     is the hrd3d_1129 w3dh.py tph method, reused verbatim: T_23 equals its cached tph exactly (max rel diff 0).
   - kappa_23 and rho_23 belong to the cell holding the 2/3 crossing.
   - Every column reaches both depths.
3. Opacity: the run's own he_opac_table, fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt (asserted equal
   to the renderer's). It includes electron scattering. kappa_R is bilinear in (log T, log rho) and clamped to the table
   box, as the code does. Gas T = (gamma-1) mu m_u eint/(k_B rho), with mu 0.6215 (m35mms) and 0.6220 (m35zams).

Column medians, r_23 [cm] / T_23 [K] / T_1 [K]:
- m35mms: 9.49e11 / 3.49e4 / 3.64e4 (last dump; the other two are within 0.4 % in r and 1 % in T)
- m35zams: 5.494e11 / 4.18e4 / 4.42e4

-- Caltech, for Jing-Ze Ma (with Claude Opus 5.5)
