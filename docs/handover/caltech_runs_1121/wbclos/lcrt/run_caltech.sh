#!/bin/bash
# NOTE 30t: lcrt.py (orion 4ce095fe7, unchanged copy) in the renderer env, CPU only
source /resnick/groups/carnegie_poc/jingze/e1s_1014/pagework/env.sh; source /resnick/groups/carnegie_poc/jingze/vis3d/venv/bin/activate
export CUDA_VISIBLE_DEVICES='' OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/resnick/groups/carnegie_poc/jingze/vis3d/.mpl
cd /resnick/groups/carnegie_poc/jingze/lcrt_1130
echo "== grey"; python lcrt.py --grey
for s in m35mms m35zams bsg t9mlt; do echo "== $s $(date)"; python lcrt.py $s 100 --workers 8 2>&1 | grep -v EGL; echo "DONE $s"; done
echo ALLDONE
