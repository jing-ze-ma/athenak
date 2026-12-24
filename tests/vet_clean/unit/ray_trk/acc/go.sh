#!/bin/bash
# go.sh JOB NODE GPU BIN LIST LOG : trk_test on a list, one GPU, gpulk lock as rb.sh
G=/resnick/scratch/jingze/dbg_1216 J=$1 N=$2 k=$3 T=/resnick/scratch/jingze/l3_1220/trk; case $N in hpc-sm-01-09) exit 1;; esac
exec 20>$G/gq101/gpulk/${J}_$k; flock -n 20 || { echo "gpu $J $k held"; exit 6; }; echo "trk acc $6 pid $$" > $G/gq101/gpulk/${J}_$k.who
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-13.2.0-w55nxkl cuda/12.9.0-none-none-pfmzfdv >/dev/null 2>&1
srun --overlap --jobid=$J -w $N -N1 -n1 -c32 --mem=150G --gres=gpu:nvidia_h200:4 -t 15 -J dbg_trk env CUDA_VISIBLE_DEVICES=$k OMP_NUM_THREADS=1 $T/$4 $T/acc/$5 < /dev/null > $T/acc/$6 2>&1; echo "rc=$?" >> $T/acc/$6
