#!/bin/bash
# arm_bx.sh NAME KEYS...: one BENCHX arm on the 4 H200 of this job, fresh from the IC, nvidia-smi log every 5 s, rst deleted at the end
. /resnick/groups/carnegie_poc/jingze/b1_1124/lib.sh; unset O; envs; unset SDO_PRINT SDO_CELL
B=$J/benchx_1205; NM=$1; shift; d=$B/$NM; mkdir -p $d; cd $d; BN=$J/wt_orion1121/bin/athena_r32_3fa10f44a; DK=$B/deckL_benchx.athinput; K="$*"
echo "$(date '+%F %T') job $SLURM_JOB_ID $SLURM_NODELIST BIN $(md5sum < $BN | cut -c1-32) prov $(head -1 $BN.prov) deck $(md5sum < $DK | cut -c1-8) K: $K" > run.log
nvidia-smi -L >> run.log
nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 5 > smi.txt & SP=$!
t0=$(date +%s)
OMPI_MCA_io=romio321 srun -n 4 --mpi=pmix env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $BN -i $DK $K -t 00:50:00 -d $d < /dev/null > log 2>&1; rc=$?
kill $SP
echo "$(date '+%F %T') rc=$rc wall=$(( $(date +%s)-t0 )) s end: $(grep -hoE 'Terminating on [a-z ]+' log | head -1) CW $(grep -c 'CLEAN WARNING' log) WARN $(grep -c 'WARNING' log) FATAL $(grep -c '### FATAL' log) DT_RETRY $(grep -ci 'dt_retry' log) last: $(grep 'cycle=' log | tail -1)" >> run.log
echo "peak MiB per GPU: $(sort -t, -k1,1n -k2,2n smi.txt | awk -F', *' '{m[$1]=($2>m[$1])?$2:m[$1]} END{for(i in m) printf "%s:%s ",i,m[i]}')" >> run.log
echo "rst before delete: $(find $d -name '*.rst' -printf '%p %s\n' | tr '\n' ' ')" >> run.log
find $d -name '*.rst' -delete; echo "rst after delete: $(find $d -name '*.rst' | wc -l)" >> run.log
