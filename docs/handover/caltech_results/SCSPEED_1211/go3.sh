#!/bin/bash
# 09i3: lb3.sh bsl bsr t9, then tr3.sh bsl bsr; 1 H200 of 9739272, one srun --mpi=pmix per arm; waits for the NEW build and for the t9B reading (CPU) to end
W=/resnick/scratch/jingze/scspeed_1211 C=/resnick/scratch/jingze/cand4_1209; cd $W; st() { echo "$(date '+%F %T') $*" >> $W/status; }
until [ -s $C/bld_dt.out ]; do sleep 5; done; grep -q 'GATE PASS' $C/bld_dt.out || { st "dt gate not PASS: STOP"; exit 1; }
until grep -qE 'READ t9B|STOP' /resnick/scratch/jingze/nf_1210/status; do sleep 10; done
B=$C/bin/athena_fv_dn_9e1278002 N=$C/bin/athena_fv_dt_897d1cbb4; st "BASE $(md5sum < $B | cut -c1-32) NEW $(md5sum < $N | cut -c1-32)"
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
srun --overlap --jobid=9739272 -w hpc-sm-02-09 -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -J sg_apps bash -c "while sleep 3; do nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l > $W/apps_live.tmp; mv $W/apps_live.tmp $W/apps_live; done" > /dev/null 2>&1 & ap=$!
export APPS="cat $W/apps_live" LAUNCH="srun --overlap --jobid=9739272 -w hpc-sm-02-09 -N1 -n1 -c4 --mem=200G --gres=gpu:nvidia_h200:1 --mpi=pmix -J sg_arm env OMP_NUM_THREADS=1"
for P in bsl bsr t9; do bash $W/lb3.sh $W /resnick/groups/carnegie_poc/jingze/fresh_prod_1120 $W/out $B $N $P > $W/lb_$P.out 2>&1; done; st "TIMING DONE"
kill $ap; export APPS=; for P in bsl bsr; do bash $W/tr3.sh $W /resnick/groups/carnegie_poc/jingze/fresh_prod_1120 $W/out $B $N $P > $W/tr_$P.out 2>&1; done; st "TRACE DONE"
