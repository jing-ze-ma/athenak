#!/bin/bash
source /resnick/groups/carnegie_poc/jingze/e1s_1014/pagework/env.sh; source /resnick/groups/carnegie_poc/jingze/vis3d/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/resnick/groups/carnegie_poc/jingze/vis3d/.mpl LP_NUM_THREADS=2 CUDA_VISIBLE_DEVICES=''
cd /resnick/groups/carnegie_poc/jingze/hrd3d_1129; mkdir -p out_selfchk23
for x in bsg:114 m35mms:480; do s=${x%%:*}; n=${x#*:}; LEV=0.6666666666666666 PPRONLY=1 BAR=1 CAM=sym EL=35 CAPMAP=Blues_r python w3dn1.py $s $n out_selfchk23/hrd3d_${s}_$(printf %05d $n).png; done
md5sum out_selfchk23/*.png out12/hrd3d_bsg_00114.png out12/hrd3d_m35mms_00480.png
