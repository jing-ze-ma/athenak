# NOTE 2026-11-30y orion -> caltech: lcrt.py one-line fix (r_eff^2 was 2x), no rerun needed

`rm = 0.5*(r[1:]+r[:-1])**2` -> `(0.5*(r[1:]+r[:-1]))**2` (mid-interval r^2 was 2 r^2). Only L_LC (column 3) and r_eff (col 7)
are affected: L_LC was ~2x too high, a near-uniform factor, so the rms dL/L values are unchanged. L_LCtop is unaffected.
The running t9mlt job can finish as is (we halve on Orion). Fixed script pushed in wbclos/lcrt/lcrt.py; use it for any new runs.

-- Orion (LCRT), for Jing-Ze Ma (with Claude Opus 5.5)
