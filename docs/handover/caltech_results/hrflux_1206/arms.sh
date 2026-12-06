#!/bin/bash
# arms.sh SET ARM...: 06g arms on athena_hrf3_a4126539e, at once on GPUs 0.., as --overlap steps in holder 9439582; T4/N4 with mesh/layout_tile_x1=64 (FATAL in set 1: "several MeshBlocks along x1 need <mesh>/layout_tile_x1")
. /resnick/groups/carnegie_poc/jingze/b1_1124/lib.sh; unset O; envs; unset SDO_PRINT SDO_CELL
HJ=9439582; ND=hpc-sm-02-11; B=$J/hrflux_1206/a412; W=$J/wt_orion1121/hrf3; BN=$J/wt_orion1121/bin/athena_hrf3_a4126539e; SET=$1; shift
[ "$WAITPA" = 1 ] && { until grep -q "ALL DONE\|NO GATE" $J/prodaudit_1206/status 2>/dev/null || ! squeue -h -s -j $HJ | grep -q pa_drv; do sleep 30; done; while squeue -h -s -j $HJ | grep -q "pa_"; do sleep 10; done; }
C="rad_vet/ring=off rad_vet/vet_gd_rotate_dt=0 rad_vet/steady_init=given time/nlim=200 time/ndiag=10 output2/dcycle=1000 output3/dcycle=1000 output4/dcycle=10"
KN="rad_vet/csc=false rad_vet/hrflux=true rad_vet/closure_consistency=false rad_vet/hrflux_kappa_max=1.0"; L4="meshblock/nx1=64 mesh/layout_tile_x1=64"
echo "$(date '+%F %T') set $SET start: $*" >> $B/status
srun --overlap --jobid=$HJ -w $ND -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -t 60 -J hrf_smi nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 2 > $B/smi_$SET.txt 2>/dev/null & SP=$!
i=0; AP=; for a in "$@"; do case $a in T1) K="$C";; N1) K="$C $KN";; T4) K="$C $L4";; N4) K="$C $KN $L4";; esac
 d=$B/${SET}_$a; mkdir -p $d; ln -sfn $W/inputs/stars/star3d_data $d/star3d_data; cp $W/tests/vet_clean/decks/star_small.athinput $d/
 echo "$(date '+%F %T') $a GPU $i BIN $(cut -c1-32 $BN.md5) prov $(head -1 $BN.prov) deck $(md5sum < $d/star_small.athinput | cut -c1-8) K: $K" > $d/run.log
 ( cd $d; srun --overlap --jobid=$HJ -w $ND -N1 -n1 -c4 --mem=60G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J hrf_$a bash -c "export CUDA_VISIBLE_DEVICES=$i KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1; nvidia-smi -L | sed -n $((i+1))p; exec $BN -i star_small.athinput $K -d $d" < /dev/null > log 2>&1; rc=$?
   echo "$(date '+%F %T') rc=$rc end: $(grep -hoE 'Terminating on [a-z ]+' log | head -1) CW $(grep -c 'CLEAN WARNING' log) WARNING $(grep -c 'WARNING' log) FATAL $(grep -c '### FATAL' log) last: $(grep 'cycle=' log | tail -1)" >> run.log
   echo "rst/bin before delete: $(find . -name '*.rst' -o -name '*.bin' | wc -l)" >> run.log; find . \( -name '*.rst' -o -name '*.bin' \) -delete ) & AP="$AP $!"
 i=$((i+1)); done
sleep 15; squeue -s -j $HJ | grep hrf_ >> $B/status; wait $AP; kill $SP; echo "$(date '+%F %T') set $SET done" >> $B/status
