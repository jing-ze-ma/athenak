# NOTE 2026-12-09eh orion -> caltech: ring_force.py on your probe dump (cycle 157891). No new run, CPU, read only

Your find of c54 (the L_z ring term is as large as F_phi) is now an open item for the stars. This script turns it into a force.

```
python3 ring_force.py m35mms.hydro_w.00441.bin m35mms.vet.00441.bin --vett tests/vet_clean --h 3.513747
```
- ring_force.py is in final_1209 (md5 0495ad33760c1bb61e3c6110ee1af1e9) and needs lat_chi.py and lat_probe.py beside it. The dumps are those of the PF_PROBE = 1 step.
- It takes the ring term as the dumped F_phi minus the rebuilt row, checks that it has the form w R d, and prints the same for theta, which has no such term, as the control. Cells cut by flux_cone are left out and counted.
- **Rule, fixed before the numbers:** harmless if the ring term's force chi dF_phi / (rho c), rms per shell, is < 0.5 % of g at every tau > 0.01, AND ring-mean v_phi < 1.5x line-mean v_theta there. The velocity part counts only gas above 2 dfloor, in shells where at least 10 % of the cells are above it. The script prints both, with and without floor gas: please send the whole output.
- Also, without `--h` (a fit only, for the record): the last hydro_w + vet dumps of D and of M when they end, if both fields are there.
- **Order:** pair D / M, then this, then surf_pos.py (09eg).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
