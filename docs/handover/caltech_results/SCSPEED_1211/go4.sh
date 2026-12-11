#!/bin/bash
W=/resnick/scratch/jingze/scspeed_1211 C=/resnick/scratch/jingze/cand4_1209; cd $W; st() { echo "$(date '+%F %T') $*" >> $W/status; }
B=$C/bin/athena_fv_dn_9e1278002 N=$C/bin/athena_fv_dt_897d1cbb4
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
export LAUNCH="srun --overlap --jobid=9739272 -w hpc-sm-02-09 -N1 -n1 -c4 --mem=100G --gres=gpu:nvidia_h200:1 --mpi=pmix -J sg_arm env OMP_NUM_THREADS=1"
mv out/tr_bsr/ncu out/tr_bsr/ncu_nomatch; mv out/tr_bsr/n out/tr_bsr/n_timeout400
ONLYN=1 bash $W/tr3fix.sh $W /resnick/groups/carnegie_poc/jingze/fresh_prod_1120 $W/out $B $N bsr > $W/tr_bsr_fix.out 2>&1; st "TRACE FIX DONE"
