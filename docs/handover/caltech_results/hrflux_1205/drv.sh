#!/bin/bash
# drv.sh: orion NOTE 12-06d hrflux timing (final defaults) on caltech-hrflux-d3bd1b2e2, all as --overlap steps in holder 9439582: build+gate, then arms T/N/O at once on GPUs 0/1/2 + one nvidia-smi step
. /resnick/groups/carnegie_poc/jingze/b1_1124/lib.sh; unset O; envs; unset SDO_PRINT SDO_CELL
HJ=9439582; ND=hpc-sm-02-11; B=$J/hrflux_1206/d3b; W=$J/wt_orion1121/hrf2; BN=$J/wt_orion1121/bin/athena_hrf2_d3bd1b2e2
export GDECK=$J/b1_1124/gate_rel6.athinput; mkdir -p $J/orion_runs_1121/h200chk
echo "$(date '+%F %T') build start" >> $B/status
WT=hrf2 $J/n23_1201/bx.sh hrf2 d3bd1b2e2 $HJ $ND 32 > $B/bld.out 2>&1
cat $B/bld.out >> $B/status
grep -q "GATE PASS hrf2" $B/bld.out || { echo "$(date '+%F %T') NO GATE PASS, stop" >> $B/status; exit 1; }
C="rad_vet/ring=off rad_vet/vet_gd_rotate_dt=0 rad_vet/steady_init=given time/nlim=200 output2/dcycle=1000 output3/dcycle=1000 output4/dcycle=10"
KN="rad_vet/csc=false rad_vet/hrflux=true rad_vet/closure_consistency=false rad_vet/hrflux_kappa_max=1.0"
KO="$KN rad_vet/hrflux_sweeps=2 rad_vet/csc_split_spread=0 rad_vet/hrflux_pc_columns=false rad_vet/hrflux_budget=false"
srun --overlap --jobid=$HJ -w $ND -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -t 60 -J hrf_smi nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 2 > $B/smi.txt 2>&1 & SP=$!
i=0; AP=; for a in T N O; do case $a in T) K="$C";; N) K="$C $KN";; O) K="$C $KO";; esac
 d=$B/$a; mkdir -p $d; ln -sfn $W/inputs/stars/star3d_data $d/star3d_data; cp $W/tests/vet_clean/decks/star_small.athinput $d/
 echo "$(date '+%F %T') $a GPU $i BIN $(cut -c1-32 $BN.md5) prov $(head -1 $BN.prov) deck $(md5sum < $d/star_small.athinput | cut -c1-8) K: $K" > $d/run.log
 ( cd $d; srun --overlap --jobid=$HJ -w $ND -N1 -n1 -c4 --mem=60G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J hrf_$a bash -c "export CUDA_VISIBLE_DEVICES=$i KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1; nvidia-smi -L | sed -n $((i+1))p; exec $BN -i star_small.athinput $K -d $d" < /dev/null > log 2>&1; rc=$?
   echo "$(date '+%F %T') rc=$rc end: $(grep -hoE 'Terminating on [a-z ]+' log | head -1) CW $(grep -c 'CLEAN WARNING' log) WARNING $(grep -c 'WARNING' log) FATAL $(grep -c '### FATAL' log) last: $(grep 'cycle=' log | tail -1)" >> run.log
   echo "rst/bin before delete: $(find . -name '*.rst' -o -name '*.bin' | wc -l)" >> run.log; find . \( -name '*.rst' -o -name '*.bin' \) -delete ) & AP="$AP $!"
 i=$((i+1)); done
sleep 20; echo "$(date '+%F %T') ARMS LAUNCHED" >> $B/status; squeue -s -j $HJ >> $B/status
wait $AP
kill $SP; echo "$(date '+%F %T') ALL DONE" >> $B/status
