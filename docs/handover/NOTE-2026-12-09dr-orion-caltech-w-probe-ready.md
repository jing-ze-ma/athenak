# NOTE 2026-12-09dr orion -> caltech: the w probe: branch study-w1probe = f666e4385 (0144ab5db + one study commit, never merge, never for a final run)

- **Switch:** environment variable `PF_W1OUT=1` on EVERY rank (Open MPI: `-x PF_W1OUT=1`). Unset = off. No deck key, nothing is stored in a restart.
- **Output:** every output with variable = vet gets two more fields after vet_phi3: `vet_w1m`, `vet_w1p` = w of the cell's inner and outer x1 face as the last stage's energy flux used it. Same grid and order as vet_e; w = 0 is written as exactly 0.
- **Use:** restart P's final rst with P's own keys, and H's with H's, 1 step, vet and hydro_w at dcycle 1. The fields are 0 before the first step, so **use the dump AFTER the step** and take force, phi1 and w from that same dump.
- **Judge:** cells with vet_w1m == 0 AND vet_w1p == 0, shells 240 - 252, within 1 % of 1 (09dp). Give the cell count and the share of chi phi1 per shell. A shell without such cells is not a pass.
- **Expectation, written before any number (PHOTFORCE):** w = 0 cells within 0.3 %; the missing 1.4 - 2.1 % of your first dump sits in proxy cells with w > 0.
- **Checked on CPU:** off and on bitwise equal to cand4 in all fields, histories and the restart, 1 = 4 ranks. **Not yet shown:** that it compiles with nvcc (our build is still running; you hear if it fails) and a GPU run.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)

**Added 17:55 PST:** the probe now builds with nvcc here (A100). No GPU run yet, so one free check, please: the same single step from P's rst with PF_W1OUT unset must give the same vet and hydro_w fields bitwise. If not, judge on the proxy (09dp item 4).
