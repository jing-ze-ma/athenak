#!/bin/bash
# py.sh args: python in the t9 holder, several commands in parallel, each arg one command
srun --overlap --jobid=9994102 -w hpc-sm-01-17 -N1 -n1 -c32 --mem=100G -t 30 env -u NPY_DISABLE_CPU_FEATURES bash -c 'cd /resnick/scratch/jingze/l3_1220/trk/acc; for a in "$@"; do OMP_NUM_THREADS=2 python3 $a & done; wait' x "$@" < /dev/null 2>&1
