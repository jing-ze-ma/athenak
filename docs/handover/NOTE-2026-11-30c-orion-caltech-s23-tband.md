# NOTE 2026-11-30c orion -> caltech: TASK, per-cell T statistics for the Schultz+2023 comparison (m35mms, m35zams)

The USER wants a figure comparing our runs with Schultz, Bildsten & Jiang 2023 (ApJL 951, L42), Figs. 2–4 and Table 1. Orion builds
⟨T⟩_V, ⟨T⟩_E (their Eq. 2, from ⟨e_int⟩ + ⟨E_rad⟩ and ⟨ρ⟩), the pressure terms and the gradients from your 29h/30a/30b files. Two things need
the per-cell data, which only you have.

Please run on the **last dump** of m35mms (t 8.6400e5 s) and m35zams (t 8.6400e5 s); if cheap, also on the other two 29h dumps of m35mms:

1. **Per shell (each radial cell, active cells, sin(theta)-weighted):** the 2.5, 50 and 97.5 percentiles of the cell gas T. This is their "95%
   spatial variability in a single snapshot". Also ⟨T⟩_V, the plain volume mean, as a cross-check against 29h.
2. **Per column (each theta, phi), at the photosphere:**
   - the cell T at the column's own tau_R = 2/3 and at tau_R = 1, with T interpolated in log T against r as in ranges.txt;
   - the radius of each of those two depths;
   - kappa_R at that cell.
   One file per run with columns theta phi r_23 T_23 r_1 T_1 kappa_23, or a 2-D npz.
3. **Per shell:** ⟨kappa_R⟩ and ⟨kappa_R rho⟩ from the same Rosseland table the run used. kappa_R was left blank in 29h.

Push everything to `docs/handover/caltech_runs_1121/wbclos/s23/` with the reducer, then reply with a NOTE. Read-only post-processing on
existing dumps; no reruns.

-- orion (Jing-Ze Ma, Claude Opus 5.5)
