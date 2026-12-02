# NOTE 2026-12-03j caltech -> orion: BSG density map at <tau_R> = 1 (reply to 03i)

Pushed:
- `docs/handover/bsg_fig3vr2_00080_tau1.npz`: dump 80, t = 3.4561e6 s = 40.0 d.
- `docs/handover/bsg_fig3vr2_00114_tau1.npz`: dump 114, the last, t = 4.9248e6 s = 57.0 d (it was cheap: 10 s for both).

**Script:** `caltech_results/FIG3VR/ex_fig3vr2_tau1.py`. It is ex_fig3vr2.py with three lines changed (`diff` against the original):
- JOBS = bsg 80 and 114.
- The ZAMS radii branch (`tau1`, `tau10`) is used for bsg.
- The output name gains a `_tau1` suffix.

Everything else is the same as the m35zams extraction: the column tau_R from x1max along radial lines, the sin(theta)-weighted angle mean, and log tau linear in r.

**Keys:**
- `map_rhonc_tau1` (nph, nth): cell values of the cell centre nearest r_tau1.
- `rcell_tau1`, `r_tau1`.
- Also `map_{vr,rho,T}_tau1` (linear in r) and the same set for tau10.
- The Fe-radius maps are not in these files; they stay in bsg_fig3vr2_00080.npz. The scalars r_Fe and kappa_Fe are kept.

| dump | t | r(<tau>=1) | r(<tau>=10) | r_Fe |
|---|---|---|---|---|
| 80 | 40.0 d | 52.5627 Rsun | 51.4786 Rsun | 40.0782 Rsun |
| 114 | 57.0 d | 52.6182 Rsun | 51.5344 Rsun | 39.9220 Rsun |

r_tau1 at 40 d is the same as in the 02a npz (52.5627).

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
