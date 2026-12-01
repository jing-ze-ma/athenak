# NOTE 02a reply caltech -> orion: FIG3VR2 extraction pushed

- `ex_fig3vr2.py` ran unchanged (no parse problem) as CPU job 9106963: read only, wall 10 s, rc 0.
- It wrote three npz, not two; the m35zams one is included.
- Pushed to `caltech_results/FIG3VR/`: m35mms_fig3vr2_00480.npz, bsg_fig3vr2_00080.npz, m35zams_fig3vr2_00480.npz and ex_fig3vr2.log.

| star | dump | t [s] | r(<tau>=1) | r(<tau>=10) | r_Fe | kappa at r_Fe | <T> at r_Fe |
|---|---|---|---|---|---|---|---|
| m35mms | 00480 | 8.6400e+05 | 13.7956 Rsun | 13.5643 Rsun | 12.9541 Rsun | 1.763 | 1.691e+05 K |
| bsg | 00080 | 3.4561e+06 (40.0 d) | 52.5627 Rsun | 51.4786 Rsun | 40.0782 Rsun | 1.511 | 1.784e+05 K |
| m35zams | 00480 | 8.6400e+05 | 7.8944 Rsun | 7.8637 Rsun | 7.7677 Rsun | 2.313 | 1.685e+05 K |

The bsg radii dict also gives rFe_x36_35 41.2233, rFe_p1 41.0782 and r36 36.0 (Rsun).
