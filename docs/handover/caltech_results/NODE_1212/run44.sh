#!/bin/bash
# orion 09i109 bsg pair after RUN43: OT (510d9111c, prod_c1_1124/bsg/deck.athinput read-only) / C6 (cf02, c6_1212/bsg_n2 after 09i106) / OT, 4 ranks 01-15, fresh, nlim 40
W=/resnick/scratch/jingze/node_1212 C=/resnick/scratch/jingze/cand4_1209 H=9857379 N=hpc-sm-01-15
st() { echo "$(date '+%F %T') $*" >> $W/status; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
off() { grep -o '^<output[0-9]*>' $1 | tr -d '<>' | grep -vx 'output1\|output4' | sed 's/$/\/dcycle=0/' | tr '\n' ' '; }
run() { local n=$1 b=$2 dk=$3; shift 3; local D=$W/run_$n; mkdir -p $D; cd $D; st "$n start $(md5sum < $b | cut -c1-8) deck $(md5sum < $dk | cut -c1-8)"
 srun --overlap --jobid=$H -w $N -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -J smi44 nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -lms 2000 > $W/smi_$n.txt 2>/dev/null & local sp=$!
 OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 30 -J n44_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $b -i $dk -d $D time/ndiag=1 output1/dcycle=1 $(off $dk) "$@" time/nlim=40 < /dev/null > $W/log_$n 2>&1; local rc=$?; kill $sp 2>/dev/null
 st "$n done rc=$rc FATAL $(grep -ac 'FATAL ERROR' $W/log_$n) $(grep -a '^elapsed=' $W/log_$n | tail -1)"; }
OT=$C/bin/athena_fv_ot510_510d9111c C6=$C/bin/athena_fv_cf02_02e306372
until grep -q "RUN43 COMPLETE" $W/status; do sleep 30; done
run B_OT1 $OT /resnick/groups/carnegie_poc/jingze/prod_c1_1124/bsg/deck.athinput rad_vet/verbose=1
run B_C6 $C6 /resnick/scratch/jingze/c6_1212/bsg_n2.athinput rad_vet/verbose=1
run B_OT2 $OT /resnick/groups/carnegie_poc/jingze/prod_c1_1124/bsg/deck.athinput rad_vet/verbose=1
st "RUN44 COMPLETE"
