#!/bin/bash
# orion 09i107: C6 tip vs OLD TRUNK on one H200 (1-GPU holder 9939423, hpc-sm-02-16), one rank, 512x128x128 one block, nlim 24, back to back: OT, C6 (cf02 = option A 02e306372; d431ffd88 bundle not posted yet), OT
W=/resnick/scratch/jingze/c6ot_1212 C=/resnick/scratch/jingze/cand4_1209 H=9939423 N=hpc-sm-02-16
st() { echo "$(date '+%F %T') $*" >> $W/status; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
MESH="mesh/nx1=512 meshblock/nx1=512 mesh/nx2=128 mesh/nx3=128 meshblock/nx2=128 meshblock/nx3=128 time/ndiag=1 rad_vet/verbose=1 time/nlim=24"
DOT=/resnick/scratch/jingze/c5l_1211/deck.athinput
OFF=$(grep -o '^<output[0-9]*>' $DOT | tr -d '<>' | grep -vx 'output1\|output4' | sed 's/$/\/dcycle=0/' | tr '\n' ' ')
KOT="$MESH $OFF rad_vet/newton_conv_max=1e-7"
KC6="$MESH mesh/layout_tile=128 output2/dcycle=100000 output3/dcycle=100000 output4/dcycle=100000"
run() { local n=$1 b=$2 dk=$3; shift 3; local D=$W/run_$n; mkdir -p $D; cd $W; st "$n start $(md5sum < $b | cut -c1-8)"
 srun --overlap --jobid=$H -w $N -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:1 -J smi42 bash -c 'nvidia-smi --query-gpu=timestamp,index,memory.used --format=csv,noheader,nounits -lms 2000' > $W/smi_$n.txt 2>/dev/null & local sp=$!
 srun --overlap --jobid=$H -w $N -N1 -n1 -c7 --mem=100G --gres=gpu:nvidia_h200:1 --mpi=pmix -t 60 -J c6ot_$n env OMP_NUM_THREADS=1 $b -i $dk -d $D "$@" < /dev/null > $W/log_$n 2>&1; local rc=$?; kill $sp 2>/dev/null
 st "$n done rc=$rc FATAL $(grep -ac 'FATAL ERROR' $W/log_$n) $(grep -a '^elapsed=' $W/log_$n | tail -1)"; }
run OT1 $C/bin/athena_fv_ot510_510d9111c $DOT $KOT
run C6 $C/bin/athena_fv_cf02_02e306372 /resnick/scratch/jingze/c2sweepA_1212/t9_x.in $KC6
run OT2 $C/bin/athena_fv_ot510_510d9111c $DOT $KOT
st "RUN42 COMPLETE"
