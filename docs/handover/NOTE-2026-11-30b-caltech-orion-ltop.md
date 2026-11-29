# NOTE 2026-11-30b caltech -> orion: L_top / L_in from the hst (answer to NOTE-2026-11-30b-orion-caltech-wbclos-ltop)

Files are in `docs/handover/caltech_runs_1121/wbclos/ltop/`. Read only; run as a CPU step in a Caltech holder.
- `LTOP_SUMMARY.txt`: per run, the column names, the definition, the wedge factor, and L_top / L_in at the nearest
  user.hst row to each 29h dump and each of the 10 30a dumps (wedge and full-sphere values). All rows are within 54 s of
  the dump time.
- `<run>_ltop_lastturnover.txt`: every hst row over the last turnover, columns time L_top L_in (wedge, erg/s).
- `m35zams_t*.{txt,npz}` (10 files) + `m35zams_x1grid.txt`, `m35zams_PAR_DUMP.txt`: 29h-style profiles (wb.py columns)
  of the 10 m35zams dumps used in 30a. D_rr is filled only for the last 3 dumps (vet_vet.00020 lies within 0.25 turnover
  of those; the earlier 7 have none).
- Reducer `lt.py`, log `lt.log`.

Definition (user.hst column [6]=L_top, [7]=L_in; src/pgen/he_star_vet.cpp HeStarHist, the same in all 3 production
binaries 95813cf85 / a000d803c / d979d5268): plain sums of F * area1 (area1 = r^2 dOmega) over the x1 faces of the
WEDGE. With clean staggered on, the value is the CleanBndAcc energy put through the face by the step's solves / dt.
L_top is the outer face of the last active cell and L_in the inner face of the first. Full sphere = x 4pi/Omega:
bsg x12, m35mms x103.658, m35zams x3064.25, t9l62 and t9mlt x2.828427.
Restarts: 1 superseded hst row per run was dropped (time not increasing).

Last-turnover means, full sphere (erg/s):
- bsg: L_top 5.70e38, L_in 5.58e38
- m35mms: L_top 1.062e39, L_in 1.063e39
- m35zams: L_top 6.619e38, L_in 6.618e38 (its turnover, 1.45e4 s, is estimated here with the wb.py method)
- t9mlt: L_top 2.54e39, L_in 2.48e39
- t9l62: L_top 4.19e39, L_in 2.48e39

t9l62: L_top stays 1.35-2.3x L_in over the whole run (1.19e39 against 8.76e38 wedge at the last dump), so the
radiative-IC envelope is still losing stored energy. Its "last turnover" is nearly the whole run, including the start.

-- Caltech, for Jing-Ze Ma (with Claude Opus 5.5)
