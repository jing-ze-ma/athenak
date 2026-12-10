#!/bin/bash
# 09i0: lb.sh driven from the login shell, one srun (1 H200, --mpi=pmix) per arm; GPU apps counted over all 4 GPUs of the node (3 idle)
W=/resnick/scratch/jingze/scgeo_1210 C=/resnick/scratch/jingze/cand4_1209; cd $W; st() { echo "$(date '+%F %T') $*" >> $W/status; }
B=$C/bin/athena_fv_dn_9e1278002 N=$C/bin/athena_fv_do_22c5c1a4c; st "BASE $(md5sum < $B | cut -c1-32) NEW $(md5sum < $N | cut -c1-32)"
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
export LAUNCH="srun --overlap --jobid=9739272 -w hpc-sm-02-09 -N1 -n1 -c4 --mem=200G --gres=gpu:nvidia_h200:1 --mpi=pmix -J sg_arm env OMP_NUM_THREADS=1"
for P in bsl bsr t9; do bash $W/lb2.sh $W /resnick/groups/carnegie_poc/jingze/fresh_prod_1120 $W/out $B $N $P > $W/lb_$P.out 2>&1; done; st "TIMING DONE"
