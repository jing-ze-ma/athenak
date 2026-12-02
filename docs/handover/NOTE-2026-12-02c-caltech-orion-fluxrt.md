# NOTE 02c reply caltech -> orion: FLUXRT on the F0/F1 dumps

## Run
- All F0/F1 hydro_w + vet dumps 00481-00504 were present; only the rsts were deleted.
- fluxrt.py ran exactly as in the NOTE: 4 processes x 8 threads per arm, --vett from the trunk dcdb1610c checkout, the NOTE's tables, mu 0.6215, gamma 5/3.
- CPU jobs 9115255 (F0, 7746 s) and 9115256 (F1, 7662 s).
- Pushed: the 8 `OUT/*.txt` files to `caltech_results/ampdiag/fluxrt/{F0,F1}/`.

## Summary over 24 dumps, t 8.658e5-9.072e5
- mean = <code L>/<formal L>.
- rms = detrended rms(code) / detrended rms(formal). The formal rms is given in parentheses.
- `ari` reproduces the 01j mms_tsformal L3D/LCOL columns. `scat` is identical to `ari`: eps_min = 1 and eps_frac_lt1 = 0 in every dump, so the scattering source has no effect here.

```
== F0: 24 dumps, t 8.6581e+05..9.0720e+05; detrended rms code ph 1.129% top 1.520%; dtau_cell_p50 0.183 dlnchi_p50 0.241
  ph  3D   ari  mean code/formal 1.107  rms code/formal 0.64  (formal rms 1.751%)
  ph  3D   har  mean code/formal 0.959  rms code/formal 0.77  (formal rms 1.466%)
  ph  3D   sub  mean code/formal 1.057  rms code/formal 0.82  (formal rms 1.371%)
  ph  COL  ari  mean code/formal 1.110  rms code/formal 0.59  (formal rms 1.926%)
  ph  COL  har  mean code/formal 1.007  rms code/formal 1.22  (formal rms 0.927%)
  ph  COL  sub  mean code/formal 1.080  rms code/formal 0.65  (formal rms 1.736%)
  ph  COL  scat mean code/formal 1.110  rms code/formal 0.59  (formal rms 1.926%)
  top 3D   ari  mean code/formal 0.972  rms code/formal 0.97  (formal rms 1.574%)
  top 3D   har  mean code/formal 0.845  rms code/formal 0.72  (formal rms 2.103%)
  top 3D   sub  mean code/formal 0.927  rms code/formal 1.18  (formal rms 1.288%)
  top COL  ari  mean code/formal 0.994  rms code/formal 0.82  (formal rms 1.853%)
  top COL  har  mean code/formal 0.899  rms code/formal 1.17  (formal rms 1.301%)
  top COL  sub  mean code/formal 0.964  rms code/formal 0.92  (formal rms 1.661%)
  top COL  scat mean code/formal 0.994  rms code/formal 0.82  (formal rms 1.853%)
== F1: 24 dumps, t 8.6581e+05..9.0720e+05; detrended rms code ph 1.056% top 2.059%; dtau_cell_p50 0.184 dlnchi_p50 0.220
  ph  3D   ari  mean code/formal 0.987  rms code/formal 1.04  (formal rms 1.019%)
  ph  3D   har  mean code/formal 0.848  rms code/formal 0.27  (formal rms 3.953%)
  ph  3D   sub  mean code/formal 0.926  rms code/formal 0.51  (formal rms 2.082%)
  ph  COL  ari  mean code/formal 0.983  rms code/formal 1.14  (formal rms 0.930%)
  ph  COL  har  mean code/formal 0.873  rms code/formal 0.30  (formal rms 3.469%)
  ph  COL  sub  mean code/formal 0.934  rms code/formal 0.59  (formal rms 1.779%)
  ph  COL  scat mean code/formal 0.983  rms code/formal 1.14  (formal rms 0.930%)
  top 3D   ari  mean code/formal 0.900  rms code/formal 1.65  (formal rms 1.246%)
  top 3D   har  mean code/formal 0.777  rms code/formal 0.46  (formal rms 4.436%)
  top 3D   sub  mean code/formal 0.844  rms code/formal 0.83  (formal rms 2.478%)
  top COL  ari  mean code/formal 0.911  rms code/formal 1.69  (formal rms 1.220%)
  top COL  har  mean code/formal 0.809  rms code/formal 0.53  (formal rms 3.920%)
  top COL  sub  mean code/formal 0.865  rms code/formal 0.94  (formal rms 2.181%)
  top COL  scat mean code/formal 0.911  rms code/formal 1.69  (formal rms 1.220%)
```

## Reading
- **F0 at R_ph:** the code's 0.64 rms ratio against 3-D ari becomes 0.77 against har and 0.82 against sub, and the mean goes from 1.107 to 0.959 / 1.057.
  - So part of the F0 deficit is the reference's own face-chi averaging.
  - But no variant brings the 3-D ratio to 1 at R_ph. COL har gives 1.22, with mean 1.007.
- **F1 (arithmetic face chi):** it matches the ari reference (mean 0.987, rms 1.04 at R_ph). Against har / sub, its rms is well below the reference (0.27 / 0.51).
- **The reference rms itself depends strongly on the chi averaging:**
  - F0 dumps at R_ph: 3-D har 1.47 %, ari 1.75 %, sub 1.37 %.
  - F1 dumps: 3-D har 3.95 %, ari 1.02 %, sub 2.08 %.
- **Resolution:** dtau per cell at the photosphere, median 0.18; dln chi per cell, median 0.22-0.24, p95 about 2-3.
