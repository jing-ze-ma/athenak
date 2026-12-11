#!/bin/bash
# 09i9: lb4 bsl bsr t9 then tr4 bsr on 1 H200 of 9739272 (one srun --mpi=pmix per arm), after the 3 builds and the 09i8 reading
W=/resnick/scratch/jingze/scspeed_1211b C=/resnick/scratch/jingze/cand4_1209; cd $W; st() { echo "$(date '+%F %T') $*" >> $W/status; }
until [ -s $C/bld_dv.out ] && [ -s $C/bld_dw.out ] && [ -s $C/bld_dx.out ]; do sleep 10; done
for t in dv dw dx; do grep -q 'GATE PASS' $C/bld_$t.out || { st "$t gate not PASS: STOP"; exit 1; }; done
B=$C/bin/athena_fv_dv_7710ad170 L=$C/bin/athena_fv_dx_51ffd7ac1 H=$C/bin/athena_fv_dw_51ffd7ac1; st "BASE $(md5sum < $B | cut -c1-32) NEWL $(md5sum < $L | cut -c1-32) NEWH $(md5sum < $H | cut -c1-32)"
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
srun --overlap --jobid=9739272 -w hpc-sm-02-09 -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -J sg_apps bash -c "while sleep 3; do nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l > $W/apps_live.tmp; mv $W/apps_live.tmp $W/apps_live; done" > /dev/null 2>&1 & ap=$!
export APPS="cat $W/apps_live" LAUNCH="srun --overlap --jobid=9739272 -w hpc-sm-02-09 -N1 -n1 -c4 --mem=200G --gres=gpu:nvidia_h200:1 --mpi=pmix -J sg_arm env OMP_NUM_THREADS=1"
for P in bsl bsr t9; do bash $W/lb4.sh $W /resnick/groups/carnegie_poc/jingze/fresh_prod_1120 $W/out $B $L $H $P > $W/lb_$P.out 2>&1; done; st "TIMING DONE"
kill $ap; export APPS=; bash $W/tr4.sh $W /resnick/groups/carnegie_poc/jingze/fresh_prod_1120 $W/out $B $L $H bsr > $W/tr_bsr.out 2>&1; st "TRACE DONE"
