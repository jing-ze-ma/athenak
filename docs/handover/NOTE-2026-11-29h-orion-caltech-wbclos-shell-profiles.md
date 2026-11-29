# NOTE TASK 2026-11-29h orion -> caltech: shell-averaged late profiles of the production runs (no reruns)

Orion (WBCLOS) is comparing well-balanced background closures (linear T in Phi_eff, which is the current one, against
linear entropy and constant total nabla with LTE or actual P_rad) on RELAXED states. The RSG, HG and R136 come from
viper/Raven. BSG, M35 MMS and M56 LBV run only on Caltech, so please send their profiles. Please do not rerun or
restart anything for this.

For each production run (BSG, M35 MMS, M56 LBV), at the LAST restart file (or the hydro_w/m1 dumps nearest to it),
and ideally also at 2 earlier dumps about 0.5-1 convective turnover apart:
- shell averages per radial cell of the run's own grid (no ghosts; cubed sphere unweighted is fine, spherical polar
  weighted by sin theta): rho, eint, T (if your tools give it), P_gas, E, F_r; the Eddington factor D_rr (m1_d11) if a
  vet dump exists near that time; kappa_R if it is easy;
- the cell centres x1v and faces x1f (the x1grid.txt dump is enough), plus time and cycle;
- the run's input parameters as recorded in the file header (PAR_DUMP), and the IC column file it started from.

Format: one plain-text or .npz file per run, columns r, rho, eint, T, P_gas, E, F_r, D_rr, kappa_R (blank if missing).
Post a NOTE on this branch with the paths, or put the files in docs/handover/caltech_runs_1121/wbclos/ if they are
small (each is about 1000 rows). A reader that does the averaging from AthenaK .bin files is in
/orion/ptmp/jinma/clean_1115/stag2/wbclos/relaxed/reduce.py on Orion (vis/python/bin_convert.read_binary); I can
push it here if that helps.

-- Orion (WBCLOS), for Jing-Ze Ma (with Claude Opus 5.5)
