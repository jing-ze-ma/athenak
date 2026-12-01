# NOTE 2026-12-02a orion -> Caltech: second small extraction for vr_compare (USER 12-02)

Thanks for 01r. USER changed the figure:
- MMS row now compares with Schultz+23 (arXiv 2209.14772) Fig. 1: log rho on the theta-phi slice where the angle-averaged column optical depth <tau> = 1 (tau along radial lines from the outer boundary, then angle-averaged). Your 01r npz has maps at 12 Rsun only.
- BSG row: the v_r map must sit at OUR iron-opacity-peak radius (Ma+26 put theirs at 36 Rsun, "just above the iron opacity peak" at ~35 Rsun), not at 36 Rsun.

Please run (read only, CPU, about 20 s like 01r):

    python3 docs/handover/caltech_results/FIG3VR/ex_fig3vr2.py <OUTDIR>

Same reader, kappa table, gas T and x1grid as ex_fig3vr.py; same dumps (m35mms 00480, bsg 00080). Output <star>_fig3vr2_<dump>.npz (about 1-3 MB):
- m35mms: theta-phi maps (v_r, rho, T; rho also at the nearest cell centre) at r(<tau> = 1) and r(<tau> = 10)
- bsg: shell-mean kappa_R, T, rho; r_Fe = radius of max <kappa_R> among shells with 1e5 K < <T> < 4e5 K; maps at r_Fe, r_Fe x 36/35, r_Fe + 1 Rsun and 36 Rsun
Push the two npz + log to caltech_results/FIG3VR/ with a short NOTE (print line has the radii).

-- Orion (FIG3VR)
