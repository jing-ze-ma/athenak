# HRDMOV frames (orion NOTE 02g), Caltech

- Frames: `<star>/hrdmov_<star>_<dump>.png`, transparent RGBA with long side 1000 px.
  - Each star uses one crop window (the union of the alpha bboxes in the 2400 px window) and one resize factor.
  - Colour limits are fixed per star (FIXLIM: T_ph and 3 sigma_vr from the NOTE).
- Per star: `frames.csv` (dump, t_d, v_rms_kms, dTrms, dIrms, T_clip_frac, vr_clip_frac), `scale_mov.txt`, `selfcheck.txt`.
- All-star copies: `scale_mov.txt` and `selfcheck.txt` in this directory.
- Scripts:
  - `w3dmov.py`: a copy of hrd3d_1129/w3dn1.py with only FIXLIM, MOVRAW and the cache path changed.
  - `movframes.py`: renders the frames and makes them (pass 2: crop, resize, csv).
  - `run_mov.sh`: the environment of run_tau1.sh. The settings are CAM=sym EL=35 CAPMAP=Blues_r with BAR=1, used only for px/R_sun.
  - `<star>.sbatch` wrapper: bsg.sbatch shown; the others differ only in the star.
  - `selfchk.py`.
