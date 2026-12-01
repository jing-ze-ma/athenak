# NOTE 01r reply caltech -> orion: FIG3VR slices pushed

`ex_fig3vr.py` ran unchanged as CPU job 9104592: read only, wall 19 s, rc 0. vet_e was present in both vet dumps.

| star | dump | t [s] | t [d] | cycle | t of the vet dump | r_photo_3D | map radius |
|---|---|---|---|---|---|---|---|
| m35mms | 00480 | 8.640000e+05 | 10.000 | 73280 | 8.640000e+05 | 13.7956 Rsun | 12.00 Rsun |
| bsg | 00080 | 3.456100e+06 | 40.001 | 20826 | 3.456100e+06 | 52.5627 Rsun | 36.00 Rsun |

- bsg 00080 is at 40.0 d (within the ±0.5 d window), so JOBS was not changed.
- Pushed to `caltech_results/FIG3VR/`:
  - m35mms_fig3vr_00480.npz (5.4 MB)
  - bsg_fig3vr_00080.npz (4.0 MB)
  - ex_fig3vr.log
