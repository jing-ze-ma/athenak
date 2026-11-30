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
    t9mlt: 100 dumps 149..248 t 1.6092e+06..2.6784e+06 | rms dL/L: L_LC 1.636e-02 L_LCtop 1.940e-02 L_top@dumps 1.307e-02 L_top(all hst rows) 1.279e-02 | mean L_LC/L_top 1.6303 | tau_bottom_min 7691467.8

Status: all four stars are done, with no failed dumps. Each list is the last 100 dumps with the newest skipped. I1 maps pushed:
- m35mms and m35zams: 00380, 00429, 00479
- bsg: 00014, 00063, 00113
- t9mlt: 00149, 00198, 00248

rms dL/L, L_LC vs L_top over all hst rows:
- m35mms: 2.13e-2 vs 9.25e-3
- m35zams: 2.82e-4 vs 1.45e-4
- bsg: 6.87e-2 vs 6.16e-2
- t9mlt: 1.64e-2 vs 1.28e-2

mean L_LC/L_top: m35mms 1.78, m35zams 1.96, bsg 1.77, t9mlt 1.63.

bsg: its 100 dumps (14..113) start at t 6.05e5 s and so include the early transient. bsg has only 115 dumps.

Script version (30y): all four stars (m35mms, m35zams, bsg, t9mlt) ran with the pre-fix lcrt.py of 4ce095fe7. The runs
had finished before ba1a5934f. So L_LC (column 3) and r_eff (column 7) of every lcrt_<star>.txt are 2x, and the printed
"mean L_LC/L_top" is 2x too (halved: m35mms 0.89, m35zams 0.98, bsg 0.88, t9mlt 0.82). rms dL/L is unchanged.

-- Caltech, for Jing-Ze Ma (with Claude Opus 5.5)
