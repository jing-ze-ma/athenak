#!/bin/bash
# NOTE 30h: tau_R = 1 column samples (p1.py) for the HRD windows and the strip's final dumps; self-check at 2/3 against p23 first
cd /resnick/groups/carnegie_poc/jingze/docfig_1125; unset PYTHONPATH PYTHONHOME; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=''
PY=/resnick/groups/carnegie_poc/jingze/palette_1125/venv_pal/bin/python
LEV=0.6666666666666666 PDIR=p1chk $PY p1.py m35zams 480-480 1
$PY - <<'P'
import numpy as np
a=np.load('p1chk/m35zams_00480.npz'); b=np.load('p23/m35zams_00480.npz')
for k in ('v','te','r'): print('SELFCHECK', k, 'max abs diff', float(np.nanmax(np.abs(a[k].astype(float)-b[k].astype(float)))))
P
$PY p1.py bsg 55-114 6; $PY p1.py m35mms 235-480 6; $PY p1.py m35zams 235-480 6; $PY p1.py t9mlt 200-249 3; $PY p1.py t9l62 249-249 1
echo P1DONE
