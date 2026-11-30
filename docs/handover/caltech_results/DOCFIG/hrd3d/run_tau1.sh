#!/bin/bash
# NOTE 30h: the four HR insets with T_ph at tau_R = 1 (w3dn1.py); out12 / 29v6 settings (CAM=sym EL=35 CAPMAP=Blues_r), text-free; PPRONLY+BAR only adds the px per R_sun print (image = out12 path, runppr.sh)
source /resnick/groups/carnegie_poc/jingze/e1s_1014/pagework/env.sh; source /resnick/groups/carnegie_poc/jingze/vis3d/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/resnick/groups/carnegie_poc/jingze/vis3d/.mpl LP_NUM_THREADS=2 CUDA_VISIBLE_DEVICES=''
cd /resnick/groups/carnegie_poc/jingze/hrd3d_1129; mkdir -p out_tau1
for x in bsg:114 m35mms:480 m35zams:480 t9mlt:249; do s=${x%%:*}; n=${x#*:}; PPRONLY=1 BAR=1 CAM=sym EL=35 CAPMAP=Blues_r python w3dn1.py $s $n out_tau1/hrd3d_${s}_$(printf %05d $n).png; done
python - <<'PY'
import numpy as np, glob, os
from PIL import Image
for f in sorted(glob.glob('out_tau1/*.png')):
    a = np.asarray(Image.open(f)); b = np.asarray(Image.open('out12/' + os.path.basename(f)))
    if a.shape != b.shape: print('GEOMCHK', os.path.basename(f), 'SIZE DIFFERS', a.shape, b.shape); continue
    am, bm = a[..., 3] > 0, b[..., 3] > 0; d = np.abs(a[..., :3].astype(int) - b[..., :3].astype(int)).max(-1)
    print('GEOMCHK %s size %dx%d alpha identical %s (alpha max diff %d); RGB changed pixels %.4f' % (os.path.basename(f), a.shape[1], a.shape[0], (a[..., 3] == b[..., 3]).all(), np.abs(a[..., 3].astype(int) - b[..., 3].astype(int)).max(), (d > 0).mean()))
PY
echo RDONE
