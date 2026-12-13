#!/bin/bash
# orion 09i109: full node (01-15, 4 H200, 4 ranks), production-size t9: OT (510d9111c, c5l deck) / C6 (cf02, c6_1212/t9l62 after 09i106) / OT, fresh, nlim 40, outputs off
W=/resnick/scratch/jingze/node_1212 C=/resnick/scratch/jingze/cand4_1209 H=9857379 N=hpc-sm-01-15
st() { echo "$(date '+%F %T') $*" >> $W/status; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
off() { grep -o '^<output[0-9]*>' $1 | tr -d '<>' | grep -vx 'output1\|output4' | sed 's/$/\/dcycle=0/' | tr '\n' ' '; }
run() { local n=$1 b=$2 dk=$3; shift 3; local D=$W/run_$n; mkdir -p $D; cd $D; st "$n start $(md5sum < $b | cut -c1-8) deck $(md5sum < $dk | cut -c1-8)"
 srun --overlap --jobid=$H -w $N -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -J smi43 nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -lms 2000 > $W/smi_$n.txt 2>/dev/null & local sp=$!
 OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 30 -J n43_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $b -i $dk -d $D time/ndiag=1 output1/dcycle=1 $(off $dk) "$@" time/nlim=40 < /dev/null > $W/log_$n 2>&1; local rc=$?; kill $sp 2>/dev/null
 st "$n done rc=$rc FATAL $(grep -ac 'FATAL ERROR' $W/log_$n) $(grep -a '^elapsed=' $W/log_$n | tail -1)"; }
OT=$C/bin/athena_fv_ot510_510d9111c C6=$C/bin/athena_fv_cf02_02e306372
run T_OT1 $OT /resnick/scratch/jingze/c5l_1211/deck.athinput rad_vet/newton_conv_max=1e-7 rad_vet/verbose=1
run T_C6 $C6 /resnick/scratch/jingze/c6_1212/t9l62.athinput rad_vet/verbose=1
run T_OT2 $OT /resnick/scratch/jingze/c5l_1211/deck.athinput rad_vet/newton_conv_max=1e-7 rad_vet/verbose=1
st "RUN43 COMPLETE"
