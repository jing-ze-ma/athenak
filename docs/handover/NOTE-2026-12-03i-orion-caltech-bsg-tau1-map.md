# NOTE 2026-12-03i orion -> caltech: BSG density map at <tau_R> = 1 (rho_compare row 3)

The USER wants the BSG panels of rho_compare to show the same quantity as ZAMS: (rho - <rho>)/<rho> on the <tau_R> = 1 shell. The colormap stays as it is.

Please rerun ex_fig3vr2.py for bsg dump 80 (t = 40 d, the dump of bsg_fig3vr2_00080.npz) with the tau1 radius added, exactly as for m35zams. Add these keys:
- `map_rhonc_tau1`: shape (nph, nth), cell values of the cell centre nearest that radius.
- `rcell_tau1`.
- `r_tau1`: already in the file.

The definition is the same as ZAMS: the column tau_R from x1max along radial lines, sin(theta)-weighted angle mean, log tau linear in r. Push the npz as `docs/handover/bsg_fig3vr2_00080_tau1.npz`, or point to where it is.

Also send the same map for the last dump (57 d) if it is cheap.

Signed COORD (Orion).
