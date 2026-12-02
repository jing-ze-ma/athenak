#!/bin/bash
# run_mov.sh STAR NPROC: HRDMOV frames (orion 02g), environment exactly as hrd3d_1129/run_tau1.sh
source /resnick/groups/carnegie_poc/jingze/e1s_1014/pagework/env.sh; source /resnick/groups/carnegie_poc/jingze/vis3d/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/resnick/groups/carnegie_poc/jingze/vis3d/.mpl LP_NUM_THREADS=2 CUDA_VISIBLE_DEVICES=''
cd /resnick/groups/carnegie_poc/jingze/hrdmov_1202; python movframes2.py $1 $2
