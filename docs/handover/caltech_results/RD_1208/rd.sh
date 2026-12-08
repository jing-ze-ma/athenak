#!/bin/bash
# rd.sh (TASK 09ak): raydopp b98fabcd8, 2 arms per star (bsg, m35mms on 9587073; t9l62, m35zams on 9587072; lanes in parallel, serial per holder), prod-res 4 H200, fresh fresh_prod_1120 ICs,
# RCGPU5 swap decks (rcgpu_1208/decks, rad_vet/verbose = 1), 30 cycles, no bin/rst outputs, Kokkos memory-usage tool for the device peak. Reads from /resnick/groups, WRITES only under /resnick/scratch (group quota full). LOGIN-shell script, direct srun --overlap steps.
J=/resnick/groups/carnegie_poc/jingze; S=/resnick/scratch/jingze/rd_1208; DK=$J/rcgpu_1208/decks; BN=$S/bin/athena_raydopp_b98fabcd8; MU=$J/cprod_1208/kt_install/lib64/libkp_memory_usage.so
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.2.1-gcc-11.3.1-sdqrj2e hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
st() { echo "$(date '+%F %T') $*" >> $S/status; }
st "RD start pid $$: waiting for the raydopp gate"
until grep -q "BLD DONE" $S/bld.out 2>/dev/null; do sleep 30; done
grep -q "GATE PASS raydopp" $S/bld.out || { st "guard: raydopp gate not PASS: STOP ($(grep -E 'GATE|FAIL' $S/bld.out | cut -c1-200))"; exit 1; }
st "$(grep -E 'BUILD_OK|GATE' $S/bld.out | tr '\n' ' ' | cut -c1-300)"
okeys() { awk '/^<output[0-9]+>/{o=substr($1,2,length($1)-2)} /^file_type/{if ($3=="bin"||$3=="rst") print o"/dt=1e30"}' $1; }
arm() { local H=$1 N=$2 s=$3 a=$4 d=$S/runs/$3/$4; rm -rf $d; mkdir -p $d; cp $DK/${s}_C_trunk.athinput $d/deck.athinput; cd $d
  local K="time/nlim=30 time/tlim=1e30 time/ndiag=1 $(okeys $d/deck.athinput)"
  echo "$(date '+%F %T') $s $a BIN $(cut -c1-32 $BN.md5) prov $(head -1 $BN.prov) holder $H $N deck $DK/${s}_C_trunk.athinput md5 $(md5sum < deck.athinput | cut -c1-8) K: $K" > run.log
  st "$s $a start"
  OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J rd_${s}_$a env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 KOKKOS_TOOLS_LIBS=$MU $BN -i deck.athinput $K -d $d < /dev/null > log 2>&1; local rc=$?
  echo "$(date '+%F %T') rc=$rc end: $(grep -hoE 'Terminating on [a-z ]+' log | head -1) CW $(grep -c 'CLEAN WARNING' log) FATAL $(grep -c '### FATAL' log) DT_RETRY $(grep -c DT_RETRY log) last: $(grep '^elapsed=' log | tail -1)" >> run.log
  find $d \( -name '*.rst' -o -name '*.bin' \) -delete; find $d -name '*.memspace_usage' -size +50M -exec sh -c 'awk "!/^#/{if(\$3>m)m=\$3} END{print FILENAME, m}" "$1" >> peaks.txt; rm -f "$1"' _ {} \;
  st "$s $a done: $(tail -1 run.log | cut -c1-160)"; }
laneA() { for s in bsg m35mms; do arm 9587073 hpc-sm-02-09 $s R1; arm 9587073 hpc-sm-02-09 $s R2; done; st "laneA DONE"; }
laneB() { for s in t9l62 m35zams; do arm 9587072 hpc-sm-02-05 $s R1; arm 9587072 hpc-sm-02-05 $s R2; done; st "laneB DONE"; }
laneA & laneB & wait
st "RD ALL DONE"
