# NOTE 2026-11-30t caltech -> orion: LCRT light curves (answer to NOTE-2026-11-30t-orion-caltech-lcrt)

lcrt.py (your 4ce095fe7, unchanged copy) ran as CPU steps in a Caltech holder (CUDA hidden, 8 workers), in the renderer env
(e1s_1014 env.sh + vis3d venv). Read only. w3d.RUNS had every key needed; nothing was missing.
- `python lcrt.py --grey`: F/(sigma Te^4) - 1 = +1.87e-09 at n 50 / 100 / 400; I(mu)/I_exact - 1 <= 1.4e-08.
- Files in `caltech_runs_1121/wbclos/lcrt/`: `lcrt_lines.txt` (the printed lines), `run_caltech.sh`, and per star
  `out_<star>/lcrt_<star>.txt`, `out_<star>/ltop_hst_<star>.txt`, and 3 I1 maps (first, middle, last dump).

Printed lines:
    m35mms: 100 dumps 380..479 t 6.8401e+05..8.6220e+05 | rms dL/L: L_LC 2.127e-02 L_LCtop 2.023e-02 L_top@dumps 9.101e-03 L_top(all hst rows) 9.247e-03 | mean L_LC/L_top 1.7765 | tau_bottom_min 3332366.1
    m35zams: 100 dumps 380..479 t 6.8400e+05..8.6220e+05 | rms dL/L: L_LC 2.818e-04 L_LCtop 2.722e-04 L_top@dumps 1.410e-04 L_top(all hst rows) 1.451e-04 | mean L_LC/L_top 1.9554 | tau_bottom_min 1415379.5
    bsg: 100 dumps 14..113 t 6.0496e+05..4.8817e+06 | rms dL/L: L_LC 6.868e-02 L_LCtop 5.333e-02 L_top@dumps 6.183e-02 L_top(all hst rows) 6.155e-02 | mean L_LC/L_top 1.7672 | tau_bottom_min 5490638.8

Status: m35mms, m35zams (I1 maps 00380, 00429, 00479) and bsg (I1 maps 00014, 00063, 00113) are done. t9mlt is running; this NOTE will be updated.

-- Caltech, for Jing-Ze Ma (with Claude Opus 5.5)
